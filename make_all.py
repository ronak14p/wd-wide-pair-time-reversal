import sys,subprocess
from pathlib import Path
from pipeline.analysis import calculate
from pipeline.report import tables,plot
if '--fetch' in sys.argv:
    subprocess.run([sys.executable,'pipeline/fetch.py'],check=True)
t=calculate()
from pipeline.analysis import context
context()[0].to_csv("data/context.csv",index=False)
t.to_csv('data/results.csv',index=False)
for key,value in tables(t).items():
    Path('paper',key+'.tex').write_text(value)
plot(t)
subprocess.run([sys.executable,'verify.py'],check=True)
subprocess.run(['tectonic','main.tex'],cwd='paper',check=True)
