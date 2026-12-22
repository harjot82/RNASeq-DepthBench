"""Audit exported Colab output integrity and recompute count-derived metrics."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from PIL import Image
root=Path(__file__).resolve().parent;r=root/'results'
manifest=json.loads((root/'sha256.json').read_text())
for name,h in manifest.items():
    p=root/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h,name
    if p.suffix=='.png':
        with Image.open(p) as im: im.verify()
prov=json.loads((r/'provenance.json').read_text())
assert prov['status']=='COMPLETE' and len(prov['inputs'])==8
q=pd.read_csv(r/'read_qc.csv').set_index(['sample','stage'])
a=pd.read_csv(r/'alignment.csv').set_index('tag')
assert len(q)==12 and len(a)==12
assert (a.high_mapq_reads<=a.mapped_primary).all() and (a.mapped_primary<=a.input_reads).all()
assert np.allclose(a.mapping_rate,a.mapped_primary/a.input_reads)
assert np.allclose(a.high_mapq_rate,a.high_mapq_reads/a.input_reads)
for sample in q.index.get_level_values(0).unique():
    assert q.loc[(sample,'raw'),'reads']==a.loc[sample+'_raw','input_reads']
    assert q.loc[(sample,'trim'),'reads']==a.loc[sample+'_full','input_reads']
    assert q.loc[(sample,'trim'),'reads']<=q.loc[(sample,'raw'),'reads']
w=pd.read_csv(r/'strand_diagnostics.csv').pivot(index='tag',columns='strand',values='assigned')
fwd=w[1]/(w[1]+w[2]);mode=1 if (fwd>=.8).all() else 2 if (1-fwd>=.8).all() else 0
assert mode==prov['strand_mode']
mat=pd.read_csv(r/'all_gene_counts.csv',index_col=0)
count=pd.read_csv(r/'count_assignment.csv',index_col=0)
assert mat.index.is_unique and mat.shape==(4257,48)
assert np.array_equal(mat.sum().values,count.loc['Assigned',mat.columns].values)
for tag in a.index: assert count[tag].sum()==a.loc[tag,'high_mapq_reads']
meta=pd.read_csv(r/'sample_manifest.csv')
model=pd.read_csv(r/'model_gene_counts.csv',index_col=0)
assert len(meta)==42 and list(model.columns)==meta.tag.tolist()
assert model.equals(mat[meta.tag])
assert meta.groupby(['scenario','condition']).size().eq(3).all()
depth=pd.read_csv(r/'depth_audit.csv')
assert len(depth)==36 and np.allclose(depth.actual_fraction,depth.retained_reads/depth.full_reads)
assert (abs(depth.actual_fraction-depth.requested_fraction)<.03).all()
for row in depth.itertuples():
    assert count[row.tag].sum()==row.retained_reads
    assert row.full_reads==a.loc[row.sample+'_full','high_mapq_reads']
    assert (mat[row.tag]<=mat[row.sample+'_full']).all()
d=pd.read_csv(r/'depth_metrics.csv')
assert len(d)==42
for row in d.itertuples():
    x=mat[row.sample+'_full'].values;y=mat[row.sample+('_raw' if row.scenario=='raw_vs_trim' else '_'+row.scenario)].values
    ref=x>=10;cx=1e6*x/x.sum();cy=1e6*y/y.sum()
    vals=dict(genes_detected_full=(x>0).sum(),genes_detected_subset=(y>0).sum(),full_ge10=ref.sum(),full_ge10_recovered=(y[ref]>0).mean(),spearman_logCPM=spearmanr(np.log1p(cx[ref]),np.log1p(cy[ref])).statistic,MAE_log2CPM=np.abs(np.log2(cx[ref]+1)-np.log2(cy[ref]+1)).mean())
    for k,v in vals.items():assert np.isclose(v,getattr(row,k)),(row.sample,row.scenario,k)
def bh(p):
    p=np.asarray(p);n=len(p);order=np.argsort(p);out=np.empty(n)
    out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out
full=pd.read_csv(r/'DE_full.csv').set_index('gene')
gene_filter=pd.read_csv(r/'full_gene_filter.csv')
assert set(full.index)==set(gene_filter.loc[gene_filter.full_filter,'gene'])
fs=set(full.index[full.FDR<=.05])
ds=pd.read_csv(r/'DE_stability.csv')
for row in ds.itertuples():
    g=pd.read_csv(r/f'DE_{row.scenario}.csv').set_index('gene')
    assert list(g.index)==list(full.index) and np.allclose(g.FDR,bh(g.PValue))
    sig=set(g.index[g.FDR<=.05]);valid=full.logFC.notna()&g.logFC.notna()
    vals=dict(genes=len(g),discoveries=len(sig),full_discoveries=len(fs),shared=len(sig&fs),Jaccard=len(sig&fs)/len(sig|fs),full_discovery_recovery=len(sig&fs)/len(fs),foldchange_spearman=spearmanr(full.loc[valid,'logFC'],g.loc[valid,'logFC']).statistic)
    for k,v in vals.items():assert np.isclose(v,getattr(row,k)),(row.scenario,k)
print(json.dumps(dict(status='PASS',files_verified=len(manifest),gene_count_rows=len(mat),count_libraries=mat.shape[1],depth_comparisons=len(d),DE_scenarios=len(ds),DE_genes=len(full),scope='Exported-output consistency and recomputation only; no independent FASTQ alignment, BAM or edgeR refit.'),indent=2))
