"""Recheck each selected row, retain evidence, mask GT, recount and write BGZF and tabix."""
import gzip,zlib,struct,csv,sys,itertools,shutil,hashlib
from pathlib import Path
from collections import Counter
import numpy as np
def pack(fmt,*items):return struct.pack('<'+fmt,*items)
class BG:
    def __init__(self,path):
        self.file=open(path,'wb')
        self.buf=bytearray()
    def tell(self):return (self.file.tell()<<16)+len(self.buf)
    def write(self,b):
        self.buf.extend(b)
        while len(self.buf)>=60000:
            self.block(self.buf[:60000])
            del self.buf[:60000]
    def block(self,b):
        raw=zlib.compress(b,5)[2:-4]
        self.file.write(bytes.fromhex('1f8b08040000000000ff060042430200')+pack('H',len(raw)+25)+raw+pack('II',zlib.crc32(b),len(b)))
    def close(self):
        if self.buf:self.block(self.buf)
        self.block(b'')
        self.file.close()
class VCF:
    def __init__(self,path,headers,scheme):
        self.path=path
        self.bg=BG(path)
        self.idx={}
        self.h=hashlib.sha256()
        self.n=0
        for s in headers:
            if s.startswith('#CHROM'):
                self.bg.write(('##C15GroupFilter='+scheme+'_Q30_lowDP1_normalDP4_cap2_AD90_MX1\n'
                '##INFO=<ID=C15MAC,Number=1,Type=Integer,Description="Post-mask haploid minor allele count across all samples">\n'
                '##FORMAT=<ID=C15FT,Number=1,Type=String,Description="First masking reason or keep">\n').encode())
            self.bg.write(s.encode())
    def add(self,chrom,pos,line):
        k=(pos-1)>>14
        assert 0<pos<2**29
        start=self.bg.tell()
        self.bg.write(line)
        self.n+=1
        self.h.update(line)
        bins=self.idx.setdefault(chrom,{})
        bins.setdefault(k,[start,0,0])[1]=self.bg.tell()
        bins[k][2]+=1
    def close(self):
        self.bg.close()
        names=b''.join(k.encode()+b'\0' for k in self.idx)
        tb=BG(str(self.path)+'.tbi')
        tb.write(b'TBI\1'+pack('8i',len(self.idx),2,1,2,0,35,0,len(names))+names)
        for bins in self.idx.values():
            tb.write(pack('i',len(bins)+1))
            for k,(lo,hi,n) in bins.items():tb.write(pack('IiQQ',4681+k,1,lo,hi))
            tb.write(pack('IiQQQQ',37450,2,bins[min(bins)][0],bins[max(bins)][1],sum(v[2] for v in bins.values()),0))
            tb.write(pack('i',max(bins)+1))
            offset=0
            for j in range(max(bins)+1):
                if j in bins:offset=bins[j][0]
                tb.write(pack('Q',offset))
        tb.write(pack('Q',0))
        tb.close()
        with gzip.open(self.path,'rb') as f:
            h=hashlib.sha256()
            n=0
            for row in f:
                if not row.startswith(b'#'):h.update(row);n+=1
            assert h.digest()==self.h.digest() and n==self.n
        assert gzip.open(str(self.path)+'.tbi','rb').read().startswith(b'TBI\1')
        print(self.path,n,self.h.hexdigest(),flush=True)
def mask(raw,m):
    a=raw.split(':')
    gt,d,ad,mx=a[0],a[2],a[5],a[7]
    d=int(d) if d.isdigit() else 0
    if gt=='.':why='missing'
    elif d<(1 if m==1 else 4):why='lowDP'
    elif m>1 and d>2*m:why='highDP'
    elif mx=='1':why='MX'
    elif '.' in ad or sum(map(int,ad.split(',')))!=d:why='AD'
    elif int(ad.split(',')[int(gt)])/d<0.9:why='support'
    else:why='keep'
    if why!='keep':a[0]='.'
    return (-1 if a[0]=='.' else int(a[0])),d,':'.join(a+[why])
if __name__=='__main__':
    tmp=Path(sys.argv[1]);base=Path(__file__).resolve().parent
    (base/'vcf').mkdir(exist_ok=True)
    shutil.copyfile(tmp/'filter_counts.tsv',base/'filter_counts.tsv')
    stats=next(csv.DictReader((tmp/'filter_counts.tsv').open(),delimiter='\t'))
    samples=list(csv.DictReader((base/'coverage.tsv').open(),delimiter='\t'))
    meds=[int(s['median_positive']) for s in samples]
    names=[s['sample'] for s in samples]
    it=gzip.open(tmp/'subset.raw.gz','rt',encoding='ascii')
    headers=[]
    for l in it:
        headers.append(l)
        if l.startswith('#CHROM'):break
    assert headers[-1].strip().split('\t')[9:]==names
    outputs={k:VCF(base/'vcf'/(k+'.vcf.gz'),headers,k) for k in ('A_mac1','A_mac2','B_mac1','B_mac2')}
    sites=[];gt=[];depth=[];seen=set()
    for l in it:
        x=l.rstrip().split('\t')
        assert float(x[5])>=30 and len(x[3])==len(x[4])==1 and x[3]!=x[4]
        g,dp,cells=zip(*(mask(v,m) for v,m in zip(x[9:],meds)))
        an=12-g.count(-1);ac=g.count(1);mac=min(ac,an-ac)
        assert mac>0 and all(g[i:i+3].count(-1)<=1 for i in range(0,12,3))
        info=[i for i in x[7].split(';') if i.split('=')[0] not in ('.','AC','AN','NS','AF','F_MISSING')]
        x[7]=';'.join(info+[f'AC={ac}',f'AN={an}',f'NS={an}',f'AF={ac/an:.9g}',f'F_MISSING={(12-an)/12:.9g}',f'C15MAC={mac}'])
        x[8]+=':C15FT'
        line=('\t'.join(x[:9]+list(cells))+'\n').encode()
        pos=int(x[1])
        if not sites or x[0]!=sites[-1][0]:
            assert x[0] not in seen;seen.add(x[0])
        else:assert pos>sites[-1][1]
        sites.append((x[0],pos,x[3],x[4]));gt.append(g);depth.append(dp)
        for k,v in outputs.items():
            if (k[0]=='A' or an==12) and mac>=int(k[-1]):v.add(x[0],pos,line)
    for k,v in outputs.items():
        v.close()
        assert v.n==int(stats[k])
    np.savez_compressed(base/'matrix.npz',gt=np.array(gt,dtype='i1'),dp=np.array(depth,dtype='i4'),samples=names,chrom=[s[0] for s in sites],pos=[s[1] for s in sites])
