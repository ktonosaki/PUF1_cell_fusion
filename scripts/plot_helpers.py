"""Shared style and vector plotting helpers for the panel scripts.
No manuscript image pixels are used in generated panels; all marks derive from source CSVs.
"""
import os
import tempfile
os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="puf1-mpl-"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter
from matplotlib import rcParams
from analysis import symbol
from pathlib import Path

rcParams.update({
 'font.family': 'DejaVu Sans','font.size':8.5,'axes.labelsize':8.5,
 'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.linewidth':0.8,
 'xtick.major.width':0.8,'ytick.major.width':0.8,'xtick.major.size':2.5,'ytick.major.size':2.5,
 'mathtext.fontset':'dejavusans','pdf.fonttype':42,'ps.fonttype':42,
 'axes.unicode_minus':False,'figure.facecolor':'white','savefig.facecolor':'white',
 'text.color':'#202020','axes.labelcolor':'#202020','xtick.color':'#202020','ytick.color':'#202020',
})
C=['#8C8C8C','#DB8A32','#9BAC39','#27B9BB','#B47BD2','#E67F86']
INK='#202020'
MUT=r'$\it{puf1}^{C237Y}$'
SEF=r'$\it{sef17}$'
def it(x):return r'$\it{'+x.replace(' ','\\ ')+r'}$'
def cri(n):return r'$\it{At5g52140}^{CRI'+str(n)+'}$'
def comp(n):return it('At5g52140 compl'+str(n))
def construct(prom,mut=False,wrap=False,tag_first=True):
 # italicized promoter/target with the mutation rendered as superscript.
 sep='\n' if wrap else ''
 return it(prom)+':'+sep+('mNG-'+(MUT if mut else it('PUF1')) if tag_first else it('PUF1')+'-mNG')
def cross(a,b):return '♀'+('WT' if a=='WT' else MUT)+' × ♂'+('WT' if b=='WT' else MUT)
def colors(groups):return {k:C[i%len(C)] for i,k in enumerate(groups)}
def fmt(v):return f'{v:g}'
def val(d,k,m=None):
 q=d[d.group.eq(k)]
 return q[q.outcome.eq(m)].percent.to_numpy() if m is not None else q.percent.to_numpy()
def figure(w,h,letter):
 # Coordinates use reference-relative units, scale ratio fixed across all panels.
 f=plt.figure(figsize=(w/150,h/150))
 f.text(3/w,1-3/h,letter,fontsize=11.2,fontweight='bold',va='top',ha='left')
 return f
def add_axis(f,w,h,box,ylim=(0,100),ticks=None,ylabel=None,yticks=True):
 l,t,r,b=box
 a=f.add_axes([l/w,(h-b)/h,(r-l)/w,(b-t)/h])
 a.spines[['top','right']].set_visible(False)
 a.set_ylim(*ylim)
 if ticks is None:ticks=np.linspace(ylim[0],ylim[1],5)
 a.set_yticks(ticks)
 a.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:fmt(x)))
 if not yticks:a.tick_params(axis='y',left=False,labelleft=False)
 else:a.tick_params(axis='y',direction='out',pad=2.0)
 a.tick_params(axis='x',direction='out',pad=2.0)
 if ylabel:a.set_ylabel(ylabel,labelpad=3)
 return a
def dots(a,x,v,clr):
 v=np.asarray(v,float)
 assert len(v)
 # Match the equal-spaced horizontal jitter and median/IQR design of original panels.
 j=np.linspace(-0.23,0.23,len(v)) if len(v)>1 else np.array([0.])
 a.scatter(x+j,v,s=13,c=clr,alpha=.82,edgecolors='none',zorder=5,clip_on=False)
 lo,med,hi=np.quantile(v,[.25,.5,.75])
 a.plot([x,x],[lo,hi],color=INK,lw=.82,zorder=6)
 for z in (lo,hi):a.plot([x-.13,x+.13],[z,z],color=INK,lw=.82,zorder=6)
 a.plot([x-.19,x+.19],[med,med],color=INK,lw=1.0,zorder=6)
def setup(a,pos,labs,rotation=0,fontsize=8.5):
 a.set_xlim(min(pos)-.5,max(pos)+.5)
 a.set_xticks(pos,labs,rotation=rotation,ha='right' if rotation else 'center',rotation_mode='anchor',fontsize=fontsize)
def mark(a,x,y,txt):
 a.text(x,y,txt,ha='center',va='bottom',fontsize=8.2,clip_on=False)
def bracket(a,x1,x2,y,txt,dy=None):
 dy=(a.get_ylim()[1]-a.get_ylim()[0])*.04 if dy is None else dy
 a.plot([x1,x1,x2,x2],[y-dy,y,y,y-dy],lw=.7,c=INK,clip_on=False)
 a.text((x1+x2)/2,y+dy*.65,txt,ha='center',va='bottom',fontsize=8.4,clip_on=False)
def group_bracket(a,g1,g2,y,txt):
 # Lower lines span each construct; upper bridge compares construct groups.
 s=a.get_ylim()[1]-a.get_ylim()[0]; dy=s*.035
 m1=np.mean(g1);m2=np.mean(g2)
 for g,m in [(g1,m1),(g2,m2)]:
  a.plot([g[0]-.17,g[-1]+.17],[y-dy,y-dy],c=INK,lw=.7,clip_on=False)
  a.plot([m,m],[y-dy,y],c=INK,lw=.7,clip_on=False)
 a.plot([m1,m2],[y,y],c=INK,lw=.7,clip_on=False)
 a.text((m1+m2)/2,y+dy*.7,txt,ha='center',va='bottom',fontsize=8.4,clip_on=False)
def n_s(a,pos,y,text='n.s.'):
 # Reference figure draws a shared bracket from the reference to the other groups.
 r=a.get_ylim()[1]-a.get_ylim()[0];dy=r*.04
 x0=pos[0]; m=(pos[1]+pos[-1])/2
 a.plot([pos[1],pos[-1]],[y-dy,y-dy],c=INK,lw=.7,clip_on=False)
 a.plot([x0,x0,m,m],[y-dy*.8,y,y,y-dy],c=INK,lw=.7,clip_on=False)
 a.text((x0+m)/2,y+dy*.55,text,ha='center',va='bottom',fontsize=8.4,clip_on=False)
def pstr(p):return '$P$ = '+format(p,'.3g')
def linegroups(a,pos,labels,offset=-.22,fontsize=8.0):
 # construct labels centred under the line identifiers.
 for xs,label in zip(pos,labels):
  a.plot([xs[0]-.32,xs[-1]+.32],[offset,offset],transform=a.get_xaxis_transform(),lw=.68,c=INK,clip_on=False)
  a.text(np.mean(xs),offset-.035,label,transform=a.get_xaxis_transform(),ha='center',va='top',fontsize=fontsize,clip_on=False)
def ref_p(q,g1,g2):
 x=q[((q.group1==g1)&(q.group2==g2))|((q.group1==g2)&(q.group2==g1))]
 assert len(x)==1
 return x.iloc[0].p_adjusted
def dotset(a,d,groups,pos,labels,rotation=0,fontsize=8.5,cm=None):
 cm=colors(d.group.unique()) if cm is None else cm
 for k,x in zip(groups,pos):dots(a,x,val(d,k),cm[k])
 setup(a,pos,labels,rotation,fontsize)
