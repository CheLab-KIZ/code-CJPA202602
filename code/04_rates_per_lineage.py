"""04  Event rates per lineage per Myr (Table S6).
Exposure is the time each branch spends in a region in each stochastic map; a
branch that occupies k regions counts 1/k in each. Run from the repository root.
Needs results/dispersal_events.csv from 01_count_events.R."""
import numpy as np,pandas as pd
O='results'; A='ABCDHIJPST'; NB=70
z=pd.read_csv('data/stochastic_maps/all_transitions_by_branch.csv.gz',dtype=str,usecols='BSMreplicate Clade nodeStart nodeEnd ageStart ageEnd rangeAncestor rangeStart rangeEnd transitionCladogType transitionAnag transitionTime'.split())
for c in('ageStart','ageEnd'): z[c]=z[c].astype(float)
z['m']=z.BSMreplicate.astype(int)-1; z['t']=pd.to_numeric(z.transitionTime,errors='coerce')
z=z.sort_values(['m','Clade','nodeStart','nodeEnd','t'],ascending=[True,True,True,True,False],kind='stable')
X=np.zeros((100,10,NB)); cum=lambda a:np.clip(a-np.arange(NB),0,1); bad=0; seg=[]
prev=None
def put(m,st,u,v):
    ks=[A.index(r) for r in st if r in A]
    if ks and u>v:
        w=(cum(u)-cum(v))/len(st)
        for k in ks: X[m,k]+=w
key=None
for m,c,ns,ne,a,b,s,e,an,t in zip(z.m,z.Clade,z.nodeStart,z.nodeEnd,z.ageStart,z.ageEnd,z.rangeStart,z.rangeEnd,z.transitionAnag,z.t):
    k=(m,c,ne)
    if k!=key:
        if key is not None: put(pm,st,u,pb); bad+=st!=pe
        key,pm,st,u,pb,pe=k,m,s,a,b,e
    if t==t and '->' in an:
        x,y=[q.strip() for q in an.split('->')]; bad+=x!=st; put(m,st,u,t); st,u=y,t
put(pm,st,u,pb); print('state mismatches',bad)
d=pd.read_csv(O+'/dispersal_events.csv').rename(columns=dict(source='Source_New',sink='Sink_new',weight='event_count')); d=d[d.Source_New.isin(list(A))&d.Sink_new.isin(list(A))]
d['m']=d.BSMreplicate.astype(int)-1; d['bin']=np.floor(d.event_time).astype(int)
def ev(q): r=np.zeros((100,NB)); np.add.at(r,(q.m.values,q.bin.values),q.event_count.values); return r
I=A.index('I'); N=ev(d[(d.Source_New=='I')&d.Sink_new.isin(list('CDH'))]); S=ev(d[(d.Source_New=='I')&d.Sink_new.isin(list('TSBP'))]); T=ev(d[(d.Source_New=='I')|(d.Sink_new=='I')])
g=z.drop_duplicates(['m','Clade','nodeStart','nodeEnd']).copy(); ok=g.transitionCladogType.isin(['in_situ_speciation','in_situ_speciation_WIDE']); g['ok']=ok
g=g[g.groupby(['m','Clade','nodeStart']).ok.transform('all')]; F=np.zeros((100,10,NB))
for m,r,t in zip(g.m,g.rangeAncestor,(g.ageStart+g.ageEnd)/2):
    for k in r:
        if k in A: F[m,A.index(k),int(t)]+=.5/len(r)
print('checks: N %.1f S %.1f all %.1f in situ %.1f'%(N.sum()/100,S.sum()/100,T.sum()/100,F.sum()/100))
rows=[]; R={}
for nm,lo,hi in(('Paleogene',23,NB),('Miocene',6,23),('Plio-Pleistocene',0,6)):
    x=X[:,I,lo:hi].sum(1)
    for lab,E in(('all exchange',T),('northward',N),('southward',S),('in situ',F[:,I])):
        n=E[:,lo:hi].sum(1); r=n/x; R[nm,lab]=r; rows.append((nm,lab,n.mean(),x.mean(),r.mean(),*np.quantile(r,[.025,.975])))
o=pd.DataFrame(rows,columns='period process events lineage_Myr rate rate_2.5 rate_97.5'.split()); print(o.round(4).to_string()); o.round(4).to_csv(O+'/Table_S6_rates_per_lineage_Indochina.csv',index=False)
P=R['Paleogene','northward'],R['Miocene','northward'],R['Plio-Pleistocene','northward']; Q=R['Paleogene','southward'],R['Miocene','southward'],R['Plio-Pleistocene','southward']
print('maps with N up / S down, Paleogene to Plio-Pleistocene',(P[2]>P[0]).sum(),(Q[2]<Q[0]).sum(),'; P-M',(P[1]>P[0]).sum(),(Q[1]<Q[0]).sum(),'; M-Q',(P[2]>P[1]).sum(),(Q[2]<Q[1]).sum())
rows=[]; idx=lambda s:[A.index(c) for c in s]
for nm,s in(('Asia',A),('Northern three',"CDH"),('Indochina','I'),('India','A'),('Southern four','TSBP'),('C','C'),('D','D'),('H','H')):
    f=F[:,idx(s)].sum(1); x=X[:,idx(s)].sum(1)
    for lo,hi in((30,45),(25,30),(20,25),(15,20),(10,15),(5,10),(0,5)):
        a,b=f[:,lo:hi].sum(1),x[:,lo:hi].sum(1); v=a.sum()/b.sum(); r=a/np.where(b>0,b,np.nan); rows.append((nm,f'{lo}-{hi}',a.mean()/(hi-lo),v,*np.nanquantile(r,[.025,.975])))
o=pd.DataFrame(rows,columns='area Ma events_per_Myr rate lo hi'.split()); print(o.round(3).to_string()); o.round(4).to_csv(O+'/in_situ_rates_per_lineage_5Myr.csv',index=False)
f,x=F[:,idx('CDH')].sum(1),X[:,idx('CDH')].sum(1); a=f[:,15:25].sum(1)/x[:,15:25].sum(1); b=f[:,5:15].sum(1)/x[:,5:15].sum(1); print('north 15-25 vs 5-15: %.3f %.3f, up in %d maps'%(a.mean(),b.mean(),(b>a).sum()))
f,x=F.sum(1),X.sum(1); a=f[:,15:25].sum(1)/x[:,15:25].sum(1); b=f[:,5:15].sum(1)/x[:,5:15].sum(1); print('Asia 15-25 vs 5-15: %.3f %.3f, up in %d maps'%(a.mean(),b.mean(),(b>a).sum()))
