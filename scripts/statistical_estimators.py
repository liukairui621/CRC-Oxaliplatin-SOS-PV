"""Deterministic binary-report and clinical association estimators."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special, stats

Z95 = float(stats.norm.ppf(.975))
MISSING = 'Missing'


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as source:
        for block in iter(lambda:source.read(1024**2), b''):
            digest.update(block)
    return digest.hexdigest()


def json_read(path):
    return json.loads(Path(path).read_text())


def json_write(path, record):
    path = Path(path)
    temp = path.with_name('.'+path.name+'.tmp')
    with temp.open('x') as out:
        json.dump(record,out,ensure_ascii=False,indent=2,allow_nan=False)
        out.write('\n')
    temp.replace(path)


def tsv_write(path, records):
    path = Path(path)
    temp = path.with_name('.'+path.name+'.tmp')
    frame = records if isinstance(records,pd.DataFrame) else pd.DataFrame(records)
    frame.to_csv(temp,sep='\t',index=False,na_rep='NA',float_format='%.13g')
    temp.replace(path)


def categorical_design(data, cats, binaries=()):
    cat = pd.get_dummies(data.loc[:,list(cats)].astype(str),drop_first=True,dtype=float)
    return pd.concat([cat,data.loc[:,list(binaries)].astype(float)],axis=1)


def independent_design(focal, nuisance):
    """Preserve focal columns in given order and remove invariant/aliased nuisance."""
    first = np.ones((len(nuisance),1))
    focal_mat = np.asarray(focal,dtype=float).reshape(len(nuisance),-1)
    a = np.column_stack([first,focal_mat])
    if np.linalg.matrix_rank(a) != a.shape[1]:
        return None,[],[]
    kept, dropped = [],[]
    for name in nuisance:
        augmented = np.column_stack([a,nuisance[name].to_numpy(float)])
        if np.linalg.matrix_rank(augmented)>a.shape[1]:
            a=augmented
            kept.append(name)
        else:
            dropped.append(name)
    return a,kept,dropped


def effect(beta,se):
    if not np.isfinite(beta) or not np.isfinite(se) or se<=0:
        return {'estimate_status':'NOT_ESTIMABLE_NONFINITE'}
    lo,hi=float(beta-Z95*se),float(beta+Z95*se)
    def exp_or(x):
        return float(np.exp(x)) if -700<x<700 else None
    return {
        'estimate_status':'ESTIMATED','log_or':float(beta),'se':float(se),'or':exp_or(beta),
        'log_ci95_low':lo,'log_ci95_high':hi,'or_ci95_low':exp_or(lo),'or_ci95_high':exp_or(hi),
        'log_ci95_halfwidth':float(Z95*se),'p_two_sided':float(2*stats.norm.sf(abs(beta/se))),
    }


def _newton_logistic(x, frequency, positives, firth):
    """Jeffreys penalty, adjusted score from weighted design leverage."""
    b=np.zeros(x.shape[1])
    if not firth:
        b[0]=special.logit(positives.sum()/frequency.sum())
    def quantities(q):
        eta = x@q
        p = special.expit(eta)
        w = frequency*np.maximum(p*(1-p),1e-13)
        info = (x.T*w)@x
        sign, logdet = np.linalg.slogdet(info)
        if sign<=0:
            raise np.linalg.LinAlgError('non-positive Fisher information')
        ll=float(positives@eta-frequency@np.logaddexp(0.,eta))
        return p,w,info,ll+(.5*logdet if firth else 0.)
    for _ in range(140):
        p,w,info,obj=quantities(b)
        residual=positives-frequency*p
        if firth:
            inv = np.linalg.inv(info)
            leverage=w*np.einsum('ij,jk,ik->i',x,inv,x)
            residual += leverage*(.5-p)
        score=x.T@residual
        if np.max(np.abs(score))<5e-7:
            if not firth and np.max(np.abs(b))>18:
                raise RuntimeError('potential separation')
            return b,np.linalg.inv(info)
        step=np.linalg.solve(info,score)
        mx=float(np.max(np.abs(step)))
        if mx>4:
            step *= 4/mx
        for _ in range(30):
            trial=b+step
            nxt=quantities(trial)[-1]
            if nxt>=obj-1e-10:
                b=trial
                break
            step*=.5
        else:
            raise RuntimeError('penalized update failed')
        if not firth and np.max(np.abs(b))>22:
            raise RuntimeError('potential separation')
    raise RuntimeError('logistic iteration cap')


def logit(x,y,index=1,sparse=False,collapse=True):
    if x is None or len(y)==0 or np.unique(y).size!=2:
        return {'estimate_status':'NOT_ESTIMABLE_CONSTANT_OR_ALIASED','method':'NA'}
    y=np.asarray(y,dtype=float)
    if collapse:
        x, inv, freq = np.unique(x,axis=0,return_inverse=True,return_counts=True)
        pos=np.bincount(inv, weights=y,minlength=len(freq))
    else:
        freq=np.ones(len(y))
        pos=y
    fits=(True,) if sparse else (False,True)
    for firth in fits:
        try:
            b,v=_newton_logistic(x,freq,pos,firth)
            result=effect(b[index],np.sqrt(v[index,index]))
            return result|{'method':'Firth Jeffreys penalized logistic with Wald CI' if firth else 'MLE logistic with Wald CI',
                           'firth_used':firth,'design_parameters':x.shape[1]}
        except (np.linalg.LinAlgError,RuntimeError,FloatingPointError):
            continue
    return {'estimate_status':'NOT_ESTIMABLE_LOGISTIC_CONVERGENCE','method':'Firth attempted'}


def has_binary_separation(x,y):
    """Flag zero outcome-by-level cells for binary terms before ordinary fitting."""
    if x is None:
        return False
    for col in x[:,1:].T:
        if not np.isin(col,[0.,1.]).all():
            continue
        for val in (0.,1.):
            a=y[col==val]
            if len(a) and (a.min()==a.max()):
                return True
    return False


def q_bh(frame, p_col, groups, q_col):
    frame[q_col]=np.nan
    for _, part in frame.groupby(groups,sort=False):
        yes=part.loc[part[p_col].notna(),p_col]
        if len(yes):
            frame.loc[yes.index,q_col]=stats.false_discovery_control(yes.to_numpy(),method='bh')
