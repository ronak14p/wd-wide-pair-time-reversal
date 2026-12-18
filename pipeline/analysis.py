import numpy as np
import pandas as pd
from scipy.stats import binom,binomtest

def sample():
    d=pd.read_csv('data/pairs.csv',float_precision='round_trip')
    assert d.Source1.size*2==len(set(d.Source1)|set(d.Source2))
    assert (d.R<.01).all() and (d.Plx1>0).all()
    a,b,c,e=np.deg2rad([d.RA_ICRS,d.DE_ICRS,d.RA2deg,d.DE2deg])
    def frame(ra,dec):
        C,S=np.cos,np.sin
        return (np.array([C(ra)*C(dec),S(ra)*C(dec),S(dec)]),
                np.array([-S(ra),C(ra),ra*0]),np.array([-C(ra)*S(dec),-S(ra)*S(dec),C(dec)]))
    x,u,v=frame(a,b)
    y,w,z=frame(c,e)
    h=np.cross(x,y,axis=0)
    sn=np.linalg.norm(h,axis=0)
    assert np.allclose(sn,np.sin(np.deg2rad(d.theta)),atol=1e-9)
    h/=sn
    f=u*d.pmRA1.values+v*d.pmDE1.values
    g=w*d.pmRA2.values+z*d.pmDE2.values
    dot=lambda x,y:(x*y).sum(axis=0)
    d['rad']=4.74047*(dot(g,np.cross(h,y,axis=0))-dot(f,np.cross(h,x,axis=0)))/d.Plx1
    d['side']=4.74047*dot(g-f,h)/d.Plx1
    d['angle']=3600*d.theta
    d['clean']=(d.RUWE1<1.4)&(d.RUWE2<1.4)&(d.Dup1.str.strip()=='false')&(d.Dup2.str.strip()=='false')
    d['bin']=pd.cut(d.sepAU,[300,1000,3000,10000],right=False,labels=False)
    assert np.isfinite(d[['rad','side']]).all().all()
    return d

def stats(x):
    n=len(x)
    assert not (x==0).any()
    k=int(binom.ppf(.025/12,n,.5))-1
    assert k>=0
    s=np.sort(x)
    j=int((x>0).sum())
    return dict(n=n,plus=j,median=np.median(x),lo=s[k],hi=s[-1-k],p=binomtest(j,n).pvalue,k=k)

def recovery(x,k,shift):
    # Independent fair signs applied to fixed observed magnitudes.
    m=int((abs(x)<shift).sum())
    assert not (abs(x)==shift).any()
    return binom.cdf(k-m,len(x)-m,.5)+binom.sf(len(x)-k-m-1,len(x)-m,.5)

def calculate():
    d=sample()
    main=d[d.clean&(d.angle>=3)&d.bin.notna()]
    records=[]
    for (kind,i),g in main.groupby(['BinType','bin']):
        for axis in ['rad','side']:
            x=g[axis].values
            r=stats(x)
            if axis=='rad':
                for delta in [0,.025,.05,.1,.2,.4]:
                    r[str(delta)]=recovery(x,r['k'],delta)
                for name,mask in [('strict',(g.angle>=6)&(g.R<.001)&(g.RUWE1<1.2)&(g.RUWE2<1.2)),('bright',g[['Gmag1','Gmag2']].max(axis=1)<19)]:
                    r[name+'_n']=mask.sum()
                    r[name]=g.rad[mask].median()
                r['persp']=np.median(100*np.deg2rad(g.theta))
                r['low100']=np.sort(x-100*np.deg2rad(g.theta.values))[r['k']]
                r['high100']=np.sort(x+100*np.deg2rad(g.theta.values))[-1-r['k']]
                r['other']=np.median(g.rad*g.Plx1/g.Plx2)
            records.append(dict(kind=kind,i=int(i),axis=axis,**r))
    out=pd.DataFrame(records)
    out['adj']=(12*out.p).clip(upper=1)
    return out

def context():
    d=sample()
    main=d[d.clean&(d.angle>=3)&d.bin.notna()].copy()
    main['rv']=main.dr2RV1.fillna(main.dr2RV2)
    main['correction']=np.deg2rad(main.theta)*main.rv
    main['corrected']=main.rad+main.correction
    records=[]
    for (kind,i),g in main.groupby(['BinType','bin']):
        mass=1.4 if kind=='WDMS' else 1.2
        years=np.sqrt(g.sepAU**3/mass)
        speed=2*np.pi*4.74047*g.sepAU/years
        rv=g.dropna(subset=['rv'])
        records.append(dict(kind=kind,i=int(i),period_kyr=years.median()/1000,
            speed=speed.median(),fraction_pct=5/speed.median(),
            drift100_mps=(speed*years/1e5).median(),drift1000_mps=(speed*years/1e6).median(),
            rv_n=len(rv),before=rv.rad.median(),after=rv.corrected.median(),
            flips=int((rv.rad*rv.corrected<0).sum())))
    return pd.DataFrame(records),main
