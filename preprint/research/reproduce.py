from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent
for name in 'long_evidence sequence_check paired paired_age depth flow prenatal_plot'.split():
    subprocess.run([sys.executable,'-B',str(p/(name+'.py'))],cwd=p,check=True)
