"""Public FASTQ-to-counts and post-alignment depth-sensitivity workflow."""
from pathlib import Path
import hashlib, json, shutil, subprocess, tempfile, time, re, sys
import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt

HASHES={'E_coli_aMG1.fastq':'345a945cddc0edf1da9921619f6d0da8','E_coli_aMG2.fastq':'af23576f9508e3e3f42c560f16156d57','E_coli_aMG3.fastq':'98449e1f75487de5726dee83bb0ce3f5',
'E_coli_Lb1.fastq':'bc9d8c3d54c6ff5ea6716362e4500e77','E_coli_Lb2.fastq':'0e850d599721c4172a37b3e6993fec25','E_coli_Lb3.fastq':'b9e75898be48118976e350fee8ef2af5',
'Ecoli_k12.fasta':'210e53add5e941de4c406616560c5714','Ecoli_k12.gtf':'04b2034193a25865088dd38ae0781e09'}
SAMPLES=['Lb1','Lb2','Lb3','aMG1','aMG2','aMG3']
SEEDS=[17,29,43]
FRACTIONS=[.25,.5]
THREADS=2
BASE='https://zenodo.org/records/1311269/files/'
DATADIR=Path('depthbench_data')
def md5(p):
    h=hashlib.md5()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def fetch(name):
    DATADIR.mkdir(exist_ok=True)
    p=DATADIR/name
    if p.exists() and md5(p)==HASHES[name]:return p
    errors=[]
    for url in [BASE+name+'?download=1','https://zenodo.org/record/1311269/files/'+name]:
        for attempt in range(3):
            try:
                with requests.get(url,stream=True,timeout=(20,180)) as r:
                    r.raise_for_status()
                    part=p.with_suffix(p.suffix+'.part')
                    with open(part,'wb') as out:
                        for b in r.iter_content(1024*1024):out.write(b)
                if md5(part)!=HASHES[name]:raise ValueError('MD5 mismatch')
                part.replace(p);print('Verified',name,flush=True);return p
            except (requests.RequestException,ValueError) as e:
                errors.append(str(e));time.sleep(2**attempt)
    raise RuntimeError('Cannot obtain verified '+name+': '+errors[-1])

def run_cmd(args,log,out=None):
    args=list(map(str,args))
    print('RUN',' '.join(args[:4]),flush=True)
    with open(log,'ab') as err:
        err.write(('\n$ '+' '.join(args)+'\n').encode())
        if out is None:
            subprocess.run(args,stdout=err,stderr=err,check=True)
        else:
            with open(out,'wb') as f:subprocess.run(args,stdout=f,stderr=err,check=True)

def capture(args):
    return subprocess.check_output(list(map(str,args)),stderr=subprocess.STDOUT).decode('utf-8',errors='replace').strip()

def annotation_info(fasta,gtf):
    contigs={l[1:].split()[0] for l in fasta.open() if l.startswith('>')}
    features={};genes=set();annotation_contigs=set()
    for l in gtf.open():
        if l.startswith('#'):continue
        c=l.rstrip('\n').split('\t')
        if len(c)!=9:continue
        features[c[2]]=features.get(c[2],0)+1
        if c[2]=='transcript':
            annotation_contigs.add(c[0])
            m=re.search(r'gene_id\s+"([^"]+)"',c[8])
            if m:genes.add(m.group(1))
    assert 'transcript' in features and len(genes)>1000,'Expected transcript and gene_id GTF fields'
    assert annotation_contigs<=contigs,'Reference and GTF sequence identifiers mismatch'
    return dict(contigs=sorted(contigs),feature_types=features,annotated_genes=len(genes))

def align(fq,tag,index,work,log):
    sam=work/(tag+'.sam');allbam=work/(tag+'_all.bam');bam=work/(tag+'.bam')
    run_cmd(['bowtie2','--very-sensitive','-p',THREADS,'-x',index,'-U',fq,'-S',sam],log)
    run_cmd(['samtools','sort','-@',THREADS,'-o',allbam,sam],log);sam.unlink()
    run_cmd(['samtools','quickcheck',allbam],log)
    primary=int(capture(['samtools','view','-c','-F','2304',allbam]))
    mapped=int(capture(['samtools','view','-c','-F','2308',allbam]))
    run_cmd(['samtools','view','-b','-F','2308','-q','10','-o',bam,allbam],log)
    run_cmd(['samtools','quickcheck',bam],log)
    quality=int(capture(['samtools','view','-c',bam]))
    allbam.unlink()
    assert 0<=quality<=mapped<=primary and primary>0
    return bam,dict(tag=tag,input_reads=primary,mapped_primary=mapped,high_mapq_reads=quality,mapping_rate=mapped/primary,high_mapq_rate=quality/primary)

def count(bams,strand,gtf,work,log,label):
    out=work/(label+'.txt')
    run_cmd(['featureCounts','-T',THREADS,'-t','transcript','-g','gene_id','-s',strand,'-a',gtf,'-o',out,*bams],log)
    d=pd.read_csv(out,sep='\t',comment='#').set_index('Geneid')
    mat=d.iloc[:,5:].copy();mat.columns=[Path(c).stem for c in mat.columns]
    stats=pd.read_csv(str(out)+'.summary',sep='\t').set_index('Status')
    stats.columns=[Path(c).stem for c in stats.columns]
    assert list(mat.columns)==[p.stem for p in bams]
    assert (mat>=0).all().all()
    assert np.array_equal(mat.sum().to_numpy(),stats.loc['Assigned'].to_numpy())
    return mat,stats

def compare(ref,other):
    a=np.asarray(ref,float);b=np.asarray(other,float)
    assert a.sum()>0 and b.sum()>0
    cpm_a=1e6*a/a.sum();cpm_b=1e6*b/b.sum()
    use=a>=10
    assert use.sum()>10
    return dict(genes_detected_full=int((a>0).sum()),genes_detected_subset=int((b>0).sum()),
        full_ge10=int(use.sum()),full_ge10_recovered=float((b[use]>0).mean()),
        spearman_logCPM=float(spearmanr(np.log1p(cpm_a[use]),np.log1p(cpm_b[use])).statistic),
        MAE_log2CPM=float(np.mean(np.abs(np.log2(cpm_a[use]+1)-np.log2(cpm_b[use]+1)))))

R_SCRIPT=r"""
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(edgeR))
counts <- read.csv(args[1],row.names=1,check.names=FALSE)
meta <- read.csv(args[2],stringsAsFactors=FALSE)
out <- args[3]
stopifnot(identical(colnames(counts),meta$tag))
group <- factor(meta$condition[meta$scenario=="full"],levels=c("Lb","aMG"))
design <- model.matrix(~group)
full <- counts[,meta$scenario=="full",drop=FALSE]
base <- DGEList(full,group=group)
keep <- filterByExpr(base,design=design)
stopifnot(sum(keep)>100)
write.csv(data.frame(gene=rownames(counts),full_filter=keep),file.path(out,"full_gene_filter.csv"),row.names=FALSE)
for (scenario in unique(meta$scenario)) {
  m <- counts[keep,meta$scenario==scenario,drop=FALSE]
  expressed <- rowSums(m)>0
  y <- DGEList(m[expressed,,drop=FALSE],group=group)
  y <- calcNormFactors(y)
  y <- estimateDisp(y,design)
  fit <- glmQLFit(y,design)
  qlf <- glmQLFTest(fit,coef=2)
  t <- topTags(qlf,n=Inf,sort.by="none")$table
  # All scenarios are assessed on the full-data filter universe; unexpressed
  # genes are conservatively p=1 and excluded from fold-change comparisons.
  res <- data.frame(gene=rownames(m),logFC=NA_real_,PValue=1)
  k <- match(rownames(t),res$gene)
  res$logFC[k] <- t$logFC;res$PValue[k] <- t$PValue
  res$FDR <- p.adjust(res$PValue,method="BH")
  res$scenario <- scenario
  write.csv(res,file.path(out,paste0("DE_",scenario,".csv")),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
"""

def run():
    work=Path(tempfile.mkdtemp(prefix='RNASeqDepth_'))
    root=work/'RNASeqDepthBench_outputs';res=root/'results';fig=root/'figures';res.mkdir(parents=True);fig.mkdir()
    log=res/'commands.log'
    fasta=fetch('Ecoli_k12.fasta');gtf=fetch('Ecoli_k12.gtf')
    annotation=annotation_info(fasta,gtf)
    print('Reference audit',annotation,flush=True)
    index=work/'ecoli';run_cmd(['bowtie2-build',fasta,index],log)
    qc=[];alignment=[];raw_bams=[];trim_bams=[]
    for sample in SAMPLES:
        fq=fetch('E_coli_'+sample+'.fastq')
        clean=work/(sample+'_clean.fastq.gz');report=work/(sample+'_fastp.json')
        run_cmd(['fastp','-i',fq,'-o',clean,'--thread',THREADS,'--length_required','25','--json',report,'--html',work/(sample+'.html')],log)
        summary=json.loads(report.read_text())['summary']
        for stage,key in [('raw','before_filtering'),('trim','after_filtering')]:
            v=summary[key]
            qc.append(dict(sample=sample,stage=stage,reads=v['total_reads'],bases=v['total_bases'],Q20=v['q20_rate'],Q30=v['q30_rate'],GC=v['gc_content']))
        raw,info=align(fq,sample+'_raw',index,work,log);raw_bams.append(raw);alignment.append(info)
        trim,info=align(clean,sample+'_full',index,work,log);trim_bams.append(trim);alignment.append(info)
        clean.unlink()
    pd.DataFrame(qc).to_csv(res/'read_qc.csv',index=False);pd.DataFrame(alignment).to_csv(res/'alignment.csv',index=False)
    q=pd.DataFrame(qc).set_index(['sample','stage']);a=pd.DataFrame(alignment).set_index('tag')
    for sample in SAMPLES:
        assert q.loc[(sample,'raw'),'reads']==a.loc[sample+'_raw','input_reads']
        assert q.loc[(sample,'trim'),'reads']==a.loc[sample+'_full','input_reads']
    # Infer library orientation using reference transcript annotation, without condition labels.
    strand_rows=[]
    for strand in [0,1,2]:
        _,st=count(trim_bams,strand,gtf,work,log,f'strand{strand}')
        for tag,v in st.loc['Assigned'].items():strand_rows.append(dict(tag=tag,strand=strand,assigned=int(v)))
    strands=pd.DataFrame(strand_rows);strands.to_csv(res/'strand_diagnostics.csv',index=False)
    w=strands.pivot(index='tag',columns='strand',values='assigned')
    fwd=w[1]/(w[1]+w[2]);rev=1-fwd
    strand=1 if (fwd>=.8).all() else 2 if (rev>=.8).all() else 0
    print('Chosen strand mode',strand,flush=True)
    allbams=raw_bams+trim_bams;meta=[]
    for sample in SAMPLES:meta.append(dict(tag=sample+'_full',sample=sample,condition='Lb' if sample.startswith('Lb') else 'aMG',scenario='full',fraction=1.,seed=0))
    depth=[]
    for frac in FRACTIONS:
        for seed in SEEDS:
            scenario=f'p{int(frac*100)}_s{seed}'
            for i,(sample,bam) in enumerate(zip(SAMPLES,trim_bams)):
                tag=sample+'_'+scenario;sub=work/(tag+'.bam')
                option=f'{seed+i}.{int(frac*100):02}'
                run_cmd(['samtools','view','-b','-s',option,'-o',sub,bam],log)
                run_cmd(['samtools','quickcheck',sub],log)
                n=int(capture(['samtools','view','-c',sub]));full=int(a.loc[sample+'_full','high_mapq_reads'])
                assert abs(n/full-frac)<.03
                depth.append(dict(tag=tag,sample=sample,scenario=scenario,requested_fraction=frac,retained_reads=n,full_reads=full,actual_fraction=n/full))
                allbams.append(sub);meta.append(dict(tag=tag,sample=sample,condition='Lb' if sample.startswith('Lb') else 'aMG',scenario=scenario,fraction=frac,seed=seed))
    pd.DataFrame(depth).to_csv(res/'depth_audit.csv',index=False)
    mat,st=count(allbams,strand,gtf,work,log,'combined')
    mat.to_csv(res/'all_gene_counts.csv');st.to_csv(res/'count_assignment.csv')
    df=pd.DataFrame(meta);df.to_csv(res/'sample_manifest.csv',index=False)
    mat[df.tag].to_csv(res/'model_gene_counts.csv')
    comparisons=[]
    for row in df[df.scenario!='full'].itertuples():
        comparisons.append(dict(sample=row.sample,scenario=row.scenario,fraction=row.fraction,seed=row.seed,**compare(mat[row.sample+'_full'],mat[row.tag])))
    for sample in SAMPLES:comparisons.append(dict(sample=sample,scenario='raw_vs_trim',fraction=1.,seed=0,**compare(mat[sample+'_full'],mat[sample+'_raw'])))
    cmp=pd.DataFrame(comparisons);cmp.to_csv(res/'depth_metrics.csv',index=False)
    # Independent edgeR fit for each depth scenario with common full-filtered gene universe.
    script=work/'edgeR.R';script.write_text(R_SCRIPT)
    run_cmd(['Rscript',script,res/'model_gene_counts.csv',res/'sample_manifest.csv',res],log)
    full=pd.read_csv(res/'DE_full.csv').set_index('gene')
    des=[]
    full_sig=set(full.index[full.FDR<=.05])
    for scenario in df.scenario.unique():
        g=pd.read_csv(res/f'DE_{scenario}.csv').set_index('gene')
        assert list(g.index)==list(full.index)
        significant=set(g.index[g.FDR<=.05]);valid=full.logFC.notna()&g.logFC.notna()
        des.append(dict(scenario=scenario,genes=len(g),discoveries=len(significant),full_discoveries=len(full_sig),
            shared=len(full_sig&significant),Jaccard=(len(full_sig&significant)/len(full_sig|significant) if full_sig|significant else np.nan),
            full_discovery_recovery=(len(full_sig&significant)/len(full_sig) if full_sig else np.nan),
            foldchange_spearman=float(spearmanr(full.loc[valid,'logFC'],g.loc[valid,'logFC']).statistic)))
    ds=pd.DataFrame(des);ds.to_csv(res/'DE_stability.csv',index=False)
    # Figures
    f,ax=plt.subplots(figsize=(8,4));pd.DataFrame(qc).pivot(index='sample',columns='stage',values='Q30').plot.bar(ax=ax,rot=0);ax.set(ylabel='Q30 base fraction',ylim=(0,1));f.tight_layout();f.savefig(fig/'quality.png',dpi=180);plt.close(f)
    f,ax=plt.subplots(figsize=(9,4));a.high_mapq_rate.plot.bar(ax=ax);ax.set(ylabel='MAPQ ≥10 mapped fraction',ylim=(0,1));f.tight_layout();f.savefig(fig/'alignment.png',dpi=180);plt.close(f)
    f,ax=plt.subplots(figsize=(7,4))
    for frac,g in cmp[cmp.scenario!='raw_vs_trim'].groupby('fraction'):
        ax.scatter(np.full(len(g),frac),g.spearman_logCPM,alpha=.5)
    ax.set(xlabel='Post-alignment retained fraction',ylabel='Spearman log-CPM vs full',xticks=FRACTIONS,ylim=(0,1.02));f.tight_layout();f.savefig(fig/'depth_correlation.png',dpi=180);plt.close(f)
    f,ax=plt.subplots(figsize=(7,4))
    for frac,g in cmp[cmp.scenario!='raw_vs_trim'].groupby('fraction'):ax.scatter(np.full(len(g),frac),g.full_ge10_recovered,alpha=.5)
    ax.set(xlabel='Retained fraction',ylabel='Recovery of full-count ≥10 genes',xticks=FRACTIONS,ylim=(0,1.02));f.tight_layout();f.savefig(fig/'depth_detection.png',dpi=180);plt.close(f)
    f,ax=plt.subplots(figsize=(8,4));ax.bar(ds.scenario,ds.discoveries);ax.tick_params(axis='x',rotation=35);ax.set(ylabel='DE genes (BH FDR ≤ 0.05)',title='Sensitivity to post-alignment depth');f.tight_layout();f.savefig(fig/'DE_stability.png',dpi=180);plt.close(f)
    f,ax=plt.subplots(figsize=(7,4));ax.scatter(full.logFC,-np.log10(np.clip(full.FDR,1e-300,1)),s=6,alpha=.6);ax.axhline(-np.log10(.05),color='gray',ls='--');ax.set(xlabel='log2 fold change (aMG vs Lb)',ylabel='−log10 BH FDR');f.tight_layout();f.savefig(fig/'volcano.png',dpi=180);plt.close(f)
    versions={k:capture(v).splitlines()[0] for k,v in {'bowtie2':['bowtie2','--version'],'samtools':['samtools','--version'],'fastp':['fastp','--version']}.items()}
    versions['featureCounts']=subprocess.run(['featureCounts','-v'],capture_output=True).stderr.decode("utf-8",errors="replace").strip()
    (res/'provenance.json').write_text(json.dumps(dict(status='COMPLETE',dataset='10.5281/zenodo.1311269',inputs=HASHES,annotation=annotation,strand_mode=strand,versions=versions,python=sys.version,fractions=FRACTIONS,seeds=SEEDS),indent=2))
    manifest={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob('*') if p.is_file()}
    (root/'sha256.json').write_text(json.dumps(manifest,indent=2))
    archive=shutil.make_archive(str(Path.cwd()/'RNASeqDepthBench_outputs'),'zip',root)
    print(ds.to_string(index=False));print(cmp.groupby('fraction')[['spearman_logCPM','full_ge10_recovered']].mean());return archive
