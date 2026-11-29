"""Re-use the complete Hodge atlas coordinates and match the GSE190452 marker display."""
import argparse
import csv
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


LABELS = {
    'Exc': 'Excitatory_neuron', 'Inh': 'Inhibitory_neuron',
    'Astro': 'Astrocyte', 'Oligo': 'Oligodendrocyte', 'OPC': 'OPC',
    'Micro': 'Microglia', 'Endo': 'Endothelial', 'Unassigned': 'Unresolved',
}


def coordinates(archive, output):
    old = pd.read_csv(archive / 'Hodge_UMAP_all_nuclei.csv.gz')
    meta = pd.read_csv(archive / 'Hodge_all_nuclei_metadata.csv.gz')
    cols = ['sample_name', 'donor', 'case', 'cell_class', 'cluster']
    pd.testing.assert_frame_equal(old[cols], meta[cols])
    cells = old[cols + ['UMAP1', 'UMAP2']].rename(columns={
        'sample_name':'cell_id', 'UMAP1':'UMAP_1', 'UMAP2':'UMAP_2',
        'cluster':'author_cluster'
    }).copy()
    cells['cell_type'] = cells.pop('cell_class').map(LABELS)
    assert len(cells) == 15928 and cells.cell_id.is_unique and not cells.isna().any().any()
    assert cells.groupby('case').donor.nunique().to_dict() == {0:4, 1:4}
    assert np.isfinite(cells[['UMAP_1','UMAP_2']]).all().all()
    cells.to_csv(output / 'Hodge_UMAP.csv.gz', index=False,
                 compression={'method':'gzip', 'mtime':0})
    return cells


def markers(cells, files, discovery, output):
    inventory = pd.read_csv(discovery / 'marker_inventory.csv')
    assert inventory.present.all() and len(inventory.gene.unique()) == 14
    wanted = set(inventory.gene)
    annot = pd.read_csv(files / 'human_MTG_2018-06-14_genes-rows.csv', dtype={'entrez_id':str})
    assert annot.gene.is_unique and wanted <= set(annot.gene)
    idx = pd.Index(cells.cell_id)
    libs = np.zeros(len(cells), dtype=np.int64)
    counts = {g: np.zeros(len(cells), dtype=np.int64) for g in wanted}
    # Stream both CSV matrices. Counts are normalized by the whole endogenous
    # library, even though only marker rows are retained in memory.
    with ZipFile(files / 'verified_counts.zip') as zf:
        members = [n for n in zf.namelist() if n.endswith('-matrix.csv')]
        assert len(members) == 2
        for name in members:
            with zf.open(name) as data:
                header = pd.Index(next(csv.reader([data.readline().decode('utf-8-sig')]))[1:])
                assert header.is_unique and len(header) == len(idx)
                take = header.get_indexer(idx)
                assert (take >= 0).all()
                for i,line in enumerate(data):
                    entrez,vals = line.split(b',',1)
                    assert entrez.decode().strip('"') == annot.entrez_id.iat[i]
                    gene = annot.gene.iat[i]
                    if gene.upper().startswith('ERCC-'):
                        continue
                    raw = np.fromstring(vals, dtype=np.int64, sep=',')
                    assert len(raw)==len(idx) and raw.min() >= 0
                    ordered = raw[take]
                    libs += ordered
                    if gene in wanted:
                        counts[gene] += ordered
            assert i+1 == len(annot)
    assert (libs > 0).all()
    rows=[]
    for marker in inventory.itertuples():
        raw = counts[marker.gene]
        cp10k = raw * (1.e4/libs)
        for label, take in cells.groupby('cell_type').indices.items():
            avg = cp10k[take].mean()
            rows.append({'view':'cell_type','label':label,'marker_group':marker.marker_group,
                         'gene':marker.gene,'n_cells':len(take),
                         'pct_expressed':100*(raw[take]>0).mean(),
                         'avg_expression':avg,'log_avg':np.log1p(avg)})
    tab = pd.DataFrame(rows)
    tab['scaled_avg'] = tab.groupby('gene').log_avg.transform(
        lambda x:(x-x.mean())/x.std(ddof=1)).clip(-2.5,2.5)
    assert len(tab)==112 and np.isfinite(tab.scaled_avg).all()
    tab.to_csv(output/'Hodge_marker_dotplots.csv',index=False)
    return tab


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('atlas',type=Path,help='Existing complete Hodge atlas source_data directory')
    p.add_argument('output',type=Path)
    p.add_argument('--raw',type=Path,help='Hodge public counts ZIP and gene annotations')
    p.add_argument('--discovery',type=Path,help='GSE190452 source_data with marker_inventory.csv')
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    c=coordinates(a.atlas,a.output)
    if a.raw:
        m=markers(c,a.raw,a.discovery,a.output)
        # The earlier Hodge panel used some different markers and another color metric.
        # Its detection percentages are nevertheless an independent check for common markers.
        old=pd.read_csv(a.atlas/'marker_dotplot.csv').assign(
            label=lambda d:d.cell_class.map(LABELS))
        j=m.merge(old[['gene','label','percent_expressed']],on=['gene','label'],validate='one_to_one')
        assert len(j)==96
        np.testing.assert_allclose(j.pct_expressed,j.percent_expressed,atol=1e-10)
        print('All eight classes and fourteen discovery markers complete.',len(c),'nuclei.',flush=True)
