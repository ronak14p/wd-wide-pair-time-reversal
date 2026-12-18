from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import binom
from pipeline.analysis import calculate,sample
from pipeline.report import tables
d=sample()
t=calculate()
pd.testing.assert_frame_equal(t,pd.read_csv('data/results.csv',float_precision='round_trip'),check_exact=True)
for key,value in tables(t).items():
    assert Path('paper',key+'.tex').read_text()==value,key
for kind,q in zip(['WDMS','WDWD'],json.loads(Path('provenance.json').read_text())['queries']):
    assert len(d[d.BinType==kind])==q['rows']
assert len(t)==12 and (t.adj>.05).all()
assert t.loc[t.adj.idxmin(),['kind','i','axis']].tolist()==['WDMS',1,'side']
assert (t.iloc[::2].adj==1).all()
assert (t.lo<0).all() and (t.hi>0).all()
assert (2*binom.cdf(t.k,t.n,.5)<=.05/12).all()
assert (2*binom.cdf(t.k+1,t.n,.5)>.05/12).all()
np.testing.assert_allclose(t.iloc[::2]['0'],2*binom.cdf(t.k[::2],t.n[::2],.5))
# Independent angular derivative from differentiating the spherical cosine law.
a,b,c,e=np.deg2rad([d.RA_ICRS,d.DE_ICRS,d.RA2deg,d.DE2deg])
C,S=np.cos,np.sin
rate=(S(c-a)*(C(b)*d.pmRA2-C(e)*d.pmRA1)
      -(C(b)*S(e)-S(b)*C(e)*C(c-a))*d.pmDE1
      -(C(e)*S(b)-S(e)*C(b)*C(c-a))*d.pmDE2)/S(np.deg2rad(d.theta))
np.testing.assert_allclose(rate*4.74047/d.Plx1,d.rad,atol=1e-6)
print('Verified cached statistics, all numerical inserts, directions and exact thresholds.')
from pipeline.analysis import context
from pipeline.content import digest
raw=pd.read_csv('data/pairs.csv',float_precision='round_trip')
for group,q in zip(['WDMS','WDWD'],json.loads(Path('provenance.json').read_text())['queries']):
    assert digest(raw[raw.BinType==group])==q['content_sha256']
scales,main=context()
pd.testing.assert_frame_equal(scales,pd.read_csv('data/context.csv',float_precision='round_trip'),check_exact=True)
assert scales.rv_n.tolist()==[748,1142,547,0,0,0]
assert main.dr2RV2.count()==0 and main.dr2RV1.count()==2437
assert scales.flips.sum()==0
assert round(abs(scales.before-scales.after).max(),6)==.002255
assert round(main.correction.abs().median(),6)==.000806
assert scales.period_kyr.round(1).tolist()==[15.8,57.9,255.8,14.3,61.3,258.9]
assert scales.drift100_mps.round(3).tolist()==[.210,.499,1.343,.187,.492,1.286]
np.testing.assert_allclose(scales.drift100_mps,10*scales.drift1000_mps)
assert round(4.74047*(10000-300)/1000,1)==46.0
assert scales.fraction_pct.round(1).tolist()==[3.8,5.8,9.5,3.8,6.2,10.1]
print('Verified archive content, perspective correction and orbital scale estimates.')
