"""Run all independent figure and table scripts. No script depends on this runner.
Install: python -m pip install -r requirements.txt
Run: python run_all.py
"""
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def natural_key(path):
    return [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', path.name)]

def main():
    scripts = [next((ROOT / folder).glob('*.py')) for folder in
               ['Figure_1', 'Figure_2', 'Figure_3', 'Figure_4', 'Figure_5', 'Figure_S1']]
    scripts += sorted((ROOT / 'Tables').glob('table*.py'), key=natural_key)
    for script in scripts:
        print('Running', script.relative_to(ROOT), flush=True)
        subprocess.run([sys.executable, str(script)], check=True)
    print(f'Completed all {len(scripts)} figure/table scripts.')

if __name__ == '__main__':
    main()
