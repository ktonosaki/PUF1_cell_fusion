#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig4e.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (add_axis, construct, dotset, figure, group_bracket, linegroups, np, pd, plt, pstr)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=380,303;f=figure(w,h,letter);a=add_axis(f,w,h,(87,62,358,233),ylabel='Ovules with mNG\nin synergid cells (%)')
    pos=np.array([0,1,2,3.4,4.4,5.4]);dotset(a,d,gs,pos,['2','3','5','1','3','4'])
    group_bracket(a,pos[:3],pos[3:],113,pstr(q.iloc[0].p_adjusted))
    linegroups(a,[pos[:3],pos[3:]],[construct('pDD65',wrap=True),construct('pDD65',mut=True,wrap=True)],offset=-.14)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig4e', *sys.argv[1:]])
