from content import digest
import requests,io,json,hashlib
import pandas as pd
from datetime import datetime,timezone
from pathlib import Path
cols='Source1 Source2 BinType RA_ICRS DE_ICRS RA2deg DE2deg Plx1 Plx2 pmRA1 pmRA2 pmDE1 pmDE2 theta sepAU R RUWE1 RUWE2 Dup1 Dup2 dr2RV1 dr2RV2 Gmag1 Gmag2'.split()
meta=dict(catalog='Gaia EDR3 via El-Badry, Rix & Heintz 2021, J/MNRAS/506/2269/catalog',doi='10.1093/mnras/stab323',queries=[])
rows=[]
for group in ['WDMS','WDWD']:
    start=datetime.now(timezone.utc).isoformat()
    r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'J/MNRAS/506/2269/catalog','-out':','.join(cols),'BinType':group,'R':'<0.01','sepAU':'300..10000','-out.max':'50000'},timeout=150)
    r.raise_for_status()
    lines=[x for x in r.text.splitlines() if x and not x.startswith('#')]
    d=pd.read_csv(io.StringIO('\n'.join(lines[:1]+lines[3:])),sep='\t',na_values=[' '*i for i in range(1,35)])
    assert list(d)==cols and 0<len(d)<50000 and (d.BinType==group).all()
    meta['queries'].append(dict(start_utc=start,end_utc=datetime.now(timezone.utc).isoformat(),url=r.url,rows=len(d),content_sha256=digest(d),response_sha256=hashlib.sha256(r.content).hexdigest()))
    rows.append(d)
pd.concat(rows).to_csv('data/pairs.csv',index=False)
Path('provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
