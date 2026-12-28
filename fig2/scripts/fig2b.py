#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig2b.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (MUT, add_axis, bracket, dotset, figure, pd, plt, pstr)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=280,320;f=figure(w,h,letter);a=add_axis(f,w,h,(76,65,253,280),ticks=[0,20,40,60,80,100],ylabel='Normal seeds (%)')
    dotset(a,d,gs,[0,1],['WT',MUT]);bracket(a,0,1,113,pstr(q.iloc[0].p_adjusted))
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig2b', *sys.argv[1:]])
