"""Rebuild all 11 figures exclusively from the supplied statistical TSVs."""
from pathlib import Path
import subprocess
import sys
P = Path(__file__).resolve().parent
(P / 'Figures').mkdir(exist_ok=True)
commands = [
    ['Generate_Figures_1_2.py'],
    ['Generate_Supplementary_Figures_S1_S5.py', '--tables', str(P/'Supplementary_Tables'), '--out', str(P/'Figures')],
    ['Generate_Supplementary_Figures_S2_S4.py'],
    ['Assemble_Refined_Figures.py'],
]
for script, *args in commands:
    print('Running', script, flush=True)
    subprocess.run([sys.executable, str(P/script), *args], cwd=P, check=True)
files = sorted((P/'Figures').glob('Figure_*.tiff'))
assert len(files)==11, f'Expected 11 TIFFs, found {len(files)}'
for file in files:
    assert file.with_suffix('.png').is_file() and file.with_suffix('.pdf').is_file()
print('All 11 figures rendered in TIFF, PNG and PDF.')
