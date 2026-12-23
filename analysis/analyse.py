import numpy as np, itertools,csv,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
z=np.load('matrix.npz')
g=z['gt'];d=z['dp'];names=z['samples'];chrom=z['chrom'];pos=z['pos']
groups=['JYPT12','JYP','JHPT8','JHP'];low=[3,4,7]
assert [i.rsplit('-',1)[0] for i in names]==[s for s in groups for _ in range(3)]
_,block=np.unique(chrom,return_inverse=True)
scores=[];pairs=[];qc=[];variants=[];summary=[];compare=[];coord={}
def save(name,cols,rows):
    with open(name+'.tsv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def mac(v):return np.minimum((v==1).sum(1),(v==0).sum(1))
def pca(v,rows,key,prune=True):
    x=v[rows].astype(float)
    p=(x==1).sum(1)/(x>=0).sum(1)
    y=np.where(x>=0,(x-p[:,None])/np.sqrt((p*(1-p))[:,None]),0)
    if prune:
        a=y/np.linalg.norm(y,axis=1)[:,None]
        sel=[];queue=[]
        for i,r in enumerate(rows):
            if queue and chrom[r]!=chrom[rows[queue[-1]]]:queue=[]
            while queue and pos[r]-pos[rows[queue[0]]]>50000:queue.pop(0)
            if any((a[i]@a[j])**2>0.20000000001 for j in queue):continue
            sel.append(i);queue.append(i)
        y=y[sel];rows=rows[sel]
        if key in ('A','B'):variants.extend((key,chrom[r],pos[r]) for r in rows)
    eig,u=np.linalg.eigh(y.T@y/len(rows))
    eig=eig[::-1].clip(0);u=u[:,::-1]
    t=u*np.sqrt(eig);pct=eig/eig.sum()*100
    assert np.allclose(t@t.T,y.T@y/len(rows))
    for j in range(3):
        sign=t[np.abs(t[:,j]).argmax(),j] if 'A' not in coord else t[:,j]@coord['A'][:,j]
        if sign<0:t[:,j]*=-1
    coord[key]=t
    for i,s in enumerate(names):
        scores.append([key,s,groups[i//3],int(i in low),len(rows),*t[i,:3],*pct[:3],(v[rows,i]<0).mean()])
    return len(rows),pct[:3]
def hudson(v,rows,key):
    x=v[rows].reshape(-1,4,3)
    n=(x>=0).sum(2);ac=(x==1).sum(2)
    assert n.min()>=2
    p=ac/n
    h=2*p*(1-p)*n/(n-1)
    for i,j in itertools.combinations(range(4),2):
        den=p[:,i]*(1-p[:,j])+p[:,j]*(1-p[:,i])
        num=den-(h[:,i]+h[:,j])/2
        check=(p[:,i]-p[:,j])**2-p[:,i]*(1-p[:,i])/(n[:,i]-1)-p[:,j]*(1-p[:,j])/(n[:,j]-1)
        assert np.allclose(num,check)
        f=num.sum()/den.sum()
        assert -1.00001<=f<=1.00001
        pairs.append([key,groups[i],groups[j],len(rows),int((den>0).sum()),num.sum(),den.sum(),f])
for cutoff in [1,2]:
    v=np.where((d<cutoff),-1,g)
    good=(v>=0).reshape(-1,4,3).sum(2).min(1)
    for minimum in (2,3):
        code=('A' if minimum==2 else 'B')+('' if cutoff==1 else '_DP2')
        mask=good>=minimum
        m=mac(v);a=np.flatnonzero(mask&(m>=1));b=np.flatnonzero(mask&(m>=2))
        hudson(v,a,code);hudson(v,b,code+'_MAC2')
        for label,idx in [('MAC1',a),('MAC2',b)]:
            for i,s in enumerate(names):
                called=v[idx,i]>=0
                qc.append([code,label,s,len(idx),called.sum(),1-called.mean(),(d[idx,i][called]==1).mean(),np.median(d[idx,i][called])])
        count,pct=pca(v,b,code)
        pca(v,b,code+'_raw',False)
        subset=v[b];rest=mac(subset[:,2:])
        both=(subset[:,:2]>=0).all(1)
        summary.append([code,len(a),len(b),count,*pct,(subset<0).mean(),both.sum(),(subset[both,0]!=subset[both,1]).sum(),(rest==0).sum()])
        if cutoff==1:
            common=np.flatnonzero(mask&(m>0)&(v[:,:3]>=0).all(1))
            hudson(v,common,code+'_fixed')
            for col in [0,1]:
                vv=v.copy();vv[:,col]=-1
                hudson(vv,common,code+'_fixed_omit_'+str(names[col]))
                idx=np.flatnonzero(mask&((vv[:,:3]>=0).sum(1)>=2)&(mac(vv)>0))
                hudson(vv,idx,code+'_omit_'+str(names[col]))
            # Common normal-depth discovery rule for checking ascertainment.
            norm=np.delete(v,low,axis=1)
            support=mask&((norm>=0).sum(1)>=8)
            hudson(v,np.flatnonzero(support&(mac(norm)>=1)),code+'_A9')
            pca(v,np.flatnonzero(support&(mac(norm)>=2)),code+'_A9')
for k1,k2 in [('A','B'),('A_DP2','B_DP2')]+[(i,i+j) for i in 'AB' for j in ['_raw','_DP2','_A9']]:
    for dims in [2,3,12]:
        def distances(k):
            x=coord[k][:,:dims]
            return np.linalg.norm(x[:,None]-x,axis=2)[np.triu_indices(12,1)]
        compare.append([k1,k2,dims,np.corrcoef(distances(k1),distances(k2))[0,1]])
save('PCA','key sample group low n PC1 PC2 PC3 pct1 pct2 pct3 missing',scores)
save('Fst','key group1 group2 sites informative sum_num sum_den Fst',pairs)
save('QC','key set sample n called missing DP1_fraction_of_called medianDP',qc)
save('Summary','key MAC1 MAC2 LD_kept PC1_pct PC2_pct PC3_pct MAC2_missing pair_called pair_discord pair_only',summary)
save('PCA_distances','set1 set2 dimensions Pearson_r',compare)
save('LD_kept','key CHROM POS',variants)
