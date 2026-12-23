"""Independent readback of four VCFs, index bins, PCA and Hudson estimators."""
import gzip,struct,csv,os,itertools,io,zlib
from pathlib import Path
import numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
z=np.load('matrix.npz')
g=z['gt'];dp=z['dp'];chr=z['chrom'];pos=z['pos']
md=[8,7,10,1,1,7,10,1,9,9,9,7]
ld=pd.read_table('LD_kept.tsv')
F=pd.read_table('Fst.tsv')
P=pd.read_table('PCA.tsv')
def chunks(filename):
    out={}
    with gzip.open(filename+'.tbi','rb') as f:
        def r(fmt):return struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
        assert f.read(4)==b'TBI\1'
        n,typ,sc,bc,ec,meta,skip,size=r('8i')
        assert (typ,sc,bc,ec,meta,skip)==(2,1,2,0,35,0)
        names=f.read(size).decode().rstrip('\0').split('\0')
        assert len(names)==n
        for s in names:
            bins={}
            for _ in range(r('i')[0]):
                k,num=r('Ii')
                if k==37450:
                    assert num==2
                    a,b,c,d=r('4Q')
                else:
                    assert num==1
                    bins[k-4681]=r('QQ')
            l=r('i')[0];linear=r(str(l)+'Q')
            for k,(start,end) in bins.items():
                assert start==linear[k] and end>start
                out[s,k]=[start,end]
        assert r('Q')[0]==0
    return out
def lines(path):
    with open(path,'rb') as file:
        pending=b'';start=0
        while True:
            h=file.read(18)
            if not h:break
            assert h[12:16]==b'BC\2\0'
            size=struct.unpack('<H',h[16:])[0]+1
            data=zlib.decompress(h+file.read(size-18),31)
            offset=file.tell()<<16
            j=0
            while True:
                p=data.find(b'\n',j)
                if p<0:break
                end=offset if p+1==len(data)==60000 else ((file.tell()-size)<<16)+(p+1)
                yield start,end,(pending+data[j:p]).decode()
                start=end;pending=b'';j=p+1
            pending+=data[j:]
        assert not pending
logs=[]
for key in ('A','B'):
    for mac in [1,2]:
        path=f'vcf/{key}_mac{mac}.vcf.gz'
        mask=np.minimum((g==1).sum(1),(g==0).sum(1))>=mac
        if key=='B':mask&=(g>=0).all(1)
        rows=np.flatnonzero(mask);idx=chunks(path);n=0;bins={}
        for start,end,line in lines(path):
            if line.startswith('#'):
                if line.startswith('#CHROM'):assert line.split('\t')[9:]==list(z['samples'])
                continue
            r=rows[n];n+=1;x=line.split('\t')
            assert (x[0],int(x[1]))==(chr[r],pos[r]) and float(x[5])>=30
            bins.setdefault((x[0],(pos[r]-1)//16384),[start,0])[1]=end
            gt=[]
            for i,c in enumerate(x[9:]):
                t=c.split(':');u=-1 if t[0]=='.' else int(t[0])
                assert u==g[r,i] and (t[-1]=='keep')==(u>=0)
                if u>=0:
                    m=md[i];d=int(t[2]);ad=list(map(int,t[5].split(',')))
                    assert (d>=1 if m==1 else 4<=d<=2*m) and t[7]=='0' and sum(ad)==d==dp[r,i] and ad[u]*10>=d*9
                gt.append(u)
            assert all(gt[j:j+3].count(-1)<=(1 if key=='A' else 0) for j in range(0,12,3))
            info=dict(v.split('=',1) for v in x[7].split(';') if '=' in v)
            ac=gt.count(1);an=12-gt.count(-1);mc=min(ac,an-ac)
            assert mc>=mac and (int(info['AC']),int(info['AN']),int(info['NS']),int(info['C15MAC']))==(ac,an,an,mc)
            assert abs(float(info['AF'])-ac/an)<1e-7 and abs(float(info['F_MISSING'])-(1-an/12))<1e-7
        assert n==len(rows) and bins==idx
        logs.append(f'{path} PASS / {n} sites / {len(idx)} tabix bins')
        v=g[rows]
        for j,(a,b) in enumerate(itertools.combinations(range(4),2)):
            def dist(aa,bb):
                u=v[:,3*aa:3*aa+3];w=v[:,3*bb:3*bb+3]
                ok=(u[:,:,None]>=0)&(w[:,None,:]>=0)
                if aa==bb:ok[:,range(3),range(3)]=False
                return ((u[:,:,None]!=w[:,None,:])&ok).sum((1,2))/ok.sum((1,2))
            fst=1-(dist(a,a)+dist(b,b)).sum()/(2*dist(a,b).sum())
            assert abs(fst-F.loc[F.key==(key if mac==1 else key+'_MAC2'),'Fst'].values[j])<1e-10
        logs.append('Hudson direct pairwise mismatch counts PASS')
    cols=set(zip(ld.loc[ld.key==key,'CHROM'],ld.loc[ld.key==key,'POS']))
    rows=[i for i in rows if (chr[i],pos[i]) in cols]
    x=g[rows].astype(float);x[x<0]=np.nan
    p=np.nanmean(x,1,keepdims=True)
    x=np.nan_to_num((x-p)/np.sqrt(p*(1-p)))
    U,S,V=np.linalg.svd(x,full_matrices=False)
    scores=P.loc[P.key==key,['PC1','PC2','PC3']].values
    assert len(cols)==len(rows)==P.loc[P.key==key,'n'].iloc[0]
    assert np.allclose(abs(scores),abs(V.T[:,:3]*S[:3]/len(rows)**.5))
    assert np.allclose(P.loc[P.key==key,['pct1','pct2','pct3']].values,100*S[:3]**2/(S**2).sum())
    logs.append('Independent PCA by SVD PASS')
Path('verification.txt').write_text('\n'.join(logs)+'\n')
print('\n'.join(logs))

