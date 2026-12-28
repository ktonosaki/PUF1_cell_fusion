#!/usr/bin/env python3
"""Statistical analysis and figure generation for fig4c.
Run directly or via the root run_all.py. Input data, comparison plans and
archived outputs are in this figure's data/, results/ and plots/ directories.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from plot_helpers import (MUT, add_axis, construct, dotset, figure, linegroups, mark, np, pd, plt, ref_p, symbol)

def render(panel,data_file,tables,pdf_file):
    d=pd.read_csv(data_file,float_precision='round_trip'); q=tables.get('pvalues'); letter=panel[-1]
    gs=list(d.group.unique()) if 'group' in d else []
    w,h=552,303;f=figure(w,h,letter);a=add_axis(f,w,h,(94,48,532,220),ylabel='Ovules with mTFP1\nin the central cell (%)')
    pos=np.array([0,1,2.4,3.4,4.4,5.4,7.2,8.2,9.2,10.2])
    dotset(a,d,gs,pos,['WT',MUT,'1','2','3','4','1','3','4','6'],fontsize=8.4)
    for x,k in zip(pos[2:],gs[2:]):mark(a,x,94,symbol(ref_p(q,'sef17',k)))
    # WT / mutant control labels vertical as in assembled plate.
    for t in a.get_xticklabels()[:2]:t.set_rotation(90);t.set_ha('right');t.set_rotation_mode('anchor')
    linegroups(a,[pos[2:6],pos[6:]], [MUT+'\n'+construct('pDD65'),MUT+'\n'+construct('pMYB98')],offset=-.12,fontsize=7.4)
    f.savefig(pdf_file,format='pdf',bbox_inches='tight',pad_inches=.025,metadata={'Creator':'PUF1 figure scripts','CreationDate':None,'ModDate':None})
    plt.close(f)

if __name__ == '__main__':
    from run_all import main
    main(['fig4c', *sys.argv[1:]])
