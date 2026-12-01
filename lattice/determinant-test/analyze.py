"""Paired quenched/sea estimates and chain-preserving blocked uncertainty."""

import argparse
import json
from pathlib import Path

import numpy as np


def load_chain(path):
    values = []
    for file in sorted(path.glob('batch-*.npz')):
        with np.load(file) as data:
            cols = [data[k] for k in ('plaquette', 'glue', 'polyakov', 'logweight', 'pion')]
            cols.append(data['logproposal'] if 'logproposal' in data else np.zeros_like(cols[3]))
            values.append(cols)
    return [np.concatenate(a) for a in zip(*values)]


def make_rows(records, shifts):
    plaq, glue, poly, logw, pion, logproposal = records
    period = glue.shape[1]
    h = period//2
    glueprod = [np.mean(glue*np.roll(glue, -t, axis=1), axis=1) for t in range(h+1)]
    raw = np.column_stack([np.ones(len(plaq)), plaq, poly, glue.mean(axis=1), *glueprod, pion[:, :h+1]])
    weights = np.exp(np.column_stack([-logproposal, logw-logproposal])-shifts)
    return weights[:, :, None]*raw[:, None, :]


def estimates(sums):
    raw = sums/sums[..., :1]
    h = (raw.shape[-1]-6)//2
    g = raw[..., 4:5+h] - raw[..., 3:4]**2
    p = raw[..., 5+h:]
    names = (['plaquette','polyakov','glue_variance'] + [f'glue_{t}_over_0' for t in range(1, h+1)]
             + [f'pion_{t}' for t in range(h+1)] + [f'pion_{t}_over_0' for t in range(1, h+1)]
             + [f'mcosh_{t}' for t in range(1, h+1)] + [f'mlog_{t}_{t+1}' for t in range(h)])
    after = np.concatenate([p[..., 2:], p[..., -2:-1]], axis=-1)
    cosh_ratio = (p[..., :-1]+after)/(2.*p[..., 1:])
    if np.any(cosh_ratio < 1.):
        raise ArithmeticError('a charged-channel cosh effective mass is unresolved')
    mcosh = np.arccosh(cosh_ratio)
    result = np.concatenate([raw[..., 1:3], g[..., :1], g[..., 1:]/g[..., :1], p,
                             p[..., 1:]/p[..., :1], mcosh, np.log(p[..., :-1]/p[..., 1:])], axis=-1)
    return names, np.concatenate([result, result[..., 1:2, :]-result[..., :1, :]], axis=-2)


def inefficiency(series):
    centered = np.asarray(series)-np.mean(series)
    n = len(centered)
    if n < 8 or not np.any(centered):
        return None
    fourier = np.fft.rfft(centered, n=2*n)
    acf = np.fft.irfft(fourier*fourier.conj(), n=2*n)[:n//2]/np.arange(n,n-n//2,-1)
    acf /= acf[0]
    pairs = [acf[i] + acf[i+1] for i in range(0, len(acf)-1, 2)]
    positive = []
    for value in pairs:
        if value <= 0.:
            break
        positive.append(value if not positive else min(positive[-1],value))
    return max(1., 2.*sum(positive)-1.)


def summary(root, prefix, block, per_chain=None):
    paths = sorted(p for p in root.glob(prefix+'-s*') if p.is_dir() and any(p.glob('batch-*.npz')))
    records = [(p, load_chain(p)) for p in paths]
    if per_chain is not None:
        if any(len(cols[0])<per_chain for _,cols in records):
            raise ValueError('a requested chain prefix has not been sampled')
        records = [(p, [col[:per_chain] for col in cols]) for p,cols in records]
    records = [(p, [col[:len(cols[0])//block*block] for col in cols]) for p, cols in records
               if len(cols[0])>=block]
    if not records:
        raise ValueError(f'No complete blocks for {prefix}')
    shifts = np.max([[(-c[5]).max(), (c[3]-c[5]).max()] for _, c in records], axis=0)
    chunks, allw, chain_info = [], [], []
    for path, cols in records:
        raw = make_rows(cols, shifts)
        chunks.extend(raw.reshape(-1, block, *raw.shape[1:]).sum(axis=1))
        allw.append(raw[:, :, 0])
        wd = raw[:, 1, 0]
        p = cols[4]
        ratio = np.dot(wd, p[:, 1]+p[:, 3])/np.dot(wd,2.*p[:, 2])
        influence = wd*(p[:, 1]+p[:, 3]-2.*ratio*p[:, 2])
        diagnostics = [inefficiency(x) for x in (cols[0], cols[3], p[:, 2], cols[2], wd, influence)]
        chain_info.append(dict(name=path.name, n=len(raw), plaquette=float(cols[0].mean()),
                               logweight_mean=float(cols[3].mean()), variance_factors=diagnostics,
                               flavour_ess=float(wd.sum()**2/np.dot(wd,wd)),
                               two_flavour_mcosh2=float(np.arccosh(ratio))))
    chunks = np.array(chunks)
    if len(chunks)<2:
        raise ValueError('need at least two blocks')
    total = chunks.sum(axis=0)
    names, values = estimates(total)
    _, jackknife = estimates(total[None, ...]-chunks)
    errors = np.sqrt((len(chunks)-1)/len(chunks)*np.sum((jackknife-jackknife.mean(axis=0))**2, axis=0))
    allw = np.concatenate(allw)
    ess = allw.sum(axis=0)**2/(allw**2).sum(axis=0)
    return dict(geometry=prefix, n=len(allw), blocks=len(chunks), block=block,
                quenched_ess=float(ess[0]), determinant_ess=float(ess[1]), chains=chain_info,
                maximum_weight_fractions=(allw.max(axis=0)/allw.sum(axis=0)).tolist(),
                variance_factor_order=['plaquette','logdet_pair','pion_2','polyakov','two_flavour_weight',
                                       'two_flavour_cosh2_influence'],
                columns=['quenched','quenched_se','two_flavours','two_flavours_se','paired_shift','paired_shift_se'],
                observables={name:np.column_stack([values[:,i],errors[:,i]]).ravel().tolist()
                             for i,name in enumerate(names)})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('prefix')
    parser.add_argument('--block', type=int, default=32)
    parser.add_argument('--per-chain', type=int, help='use exactly this many ordered samples per chain')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = json.dumps(summary(args.root, args.prefix, args.block, args.per_chain), indent=2)
    if args.out:
        args.out.write_text(result+'\n')
    else:
        print(result)
