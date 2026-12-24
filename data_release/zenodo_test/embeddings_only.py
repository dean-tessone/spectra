"""Embeddings-only release: model-input cell embeddings and cancer type per slide.

Reads the full release shards and writes one HDF5 file holding the BLUE v2
embedding of every model-input cell, a per-slide table with slide_id and
cancer type, and a checksum manifest. No images, cell coordinates, scores,
patient, tube, study or site fields are written.

Usage: embeddings_only.py SRC DST
"""
import hashlib, json, sys
from pathlib import Path
import h5py, numpy as np, pandas as pd

LABEL = {'reference_control': 'Non-cancer reference control',
         'lung_workup_control': 'Non-cancer lung-nodule work-up',
         'brca_carrier_control': 'Non-cancer BRCA-variant carrier'}


def main(src, dst):
    src, dst = Path(src), Path(dst); dst.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(src / 'slides.csv', dtype={'slide_id': str})
    s['cancer_type'] = [LABEL.get(p, c) for p, c in zip(s.population, s.cancer_type)]
    n = int(s.model_input_cells.sum())
    out = dst / 'spectra_test_embeddings.h5'
    rows, start = [], 0
    with h5py.File(out, 'w') as g:
        E = g.create_dataset('embeddings', (n, 512), 'float32', chunks=(4096, 512), compression='gzip', compression_opts=4)
        R = g.create_dataset('slide_index', (n,), 'int32')
        for shard, sub in s.groupby('shard', sort=True):
            with h5py.File(src / shard, 'r') as f:
                sl = pd.DataFrame({k: f['slides'][k][:] for k in f['slides']})
                sl['slide_id'] = sl.slide_id.str.decode('ascii')
                sl = sl.set_index('slide_id')
                mi = f['cells/model_input'][:]
                for sid in sub.slide_id:
                    a, b = int(sl.loc[sid, 'cell_start']), int(sl.loc[sid, 'cell_stop'])
                    assert (f['cells/slide_id'][a:b] == sid.encode()).all()
                    idx = np.flatnonzero(mi[a:b]) + a
                    k = len(idx); assert k == int(s.set_index('slide_id').loc[sid, 'model_input_cells'])
                    E[start:start + k] = f['features'][idx] if k else np.zeros((0, 512), 'float32')
                    rows.append((sid, start, start + k)); start += k
            print(shard, start, flush=True)
        assert start == n
        order = {r[0]: i for i, r in enumerate(rows)}
        rr = np.empty(n, 'int32')
        for i, (sid, a, b) in enumerate(rows): rr[a:b] = i
        R[:] = rr
        g.attrs['description'] = ('SPECTRA held-out test slides: BLUE v2 embedding (512-d) of every cell that '
                                  'passed the three input filters and entered SPECTRA. Row i of embeddings belongs '
                                  'to slide slides.csv row slide_index[i].')
    t = pd.DataFrame(rows, columns=['slide_id', 'row_start', 'row_stop'])
    t = t.merge(s[['slide_id', 'cancer_type']], on='slide_id')[['slide_id', 'cancer_type', 'row_start', 'row_stop']]
    t['cells'] = t.row_stop - t.row_start
    t.to_csv(dst / 'slides.csv', index=False)
    man = []
    for p in sorted(dst.glob('*')):
        if p.name in ('MANIFEST.csv', 'README.md'): continue
        h = hashlib.sha256()
        with open(p, 'rb') as fh:
            for ch in iter(lambda: fh.read(1 << 24), b''): h.update(ch)
        man.append((p.name, p.stat().st_size, h.hexdigest()))
    pd.DataFrame(man, columns=['file', 'bytes', 'sha256']).to_csv(dst / 'MANIFEST.csv', index=False)
    print(json.dumps({'slides': len(t), 'cells': n, 'bytes': sum(m[1] for m in man),
                      'cancer_types': t.cancer_type.value_counts().to_dict()}, indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:3])
