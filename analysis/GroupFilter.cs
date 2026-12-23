using System;
using System.IO;
using System.IO.Compression;
using System.Globalization;
using System.Numerics;
public static class GroupFilter {
 static readonly string[] names="JYPT12-5 JYPT12-4 JYPT12-3 JYP-4 JYP-2 JYP-1 JHPT8-4 JHPT8-3 JHPT8-2 JHP-5 JHP-4 JHP-2".Split(' ');
 static readonly int[] med={8,7,10,1,1,7,10,1,9,9,9,7};
 const int low=(1<<3)|(1<<4)|(1<<7), normal=4095-low;
 static int N(int x)=>BitOperations.PopCount((uint)x);
 static int Num(ReadOnlySpan<char> x){
  int n=0;if(x.Length==0)return -1;
  foreach(char c in x){if(c<'0'||c>'9')return -1;n=checked(n*10+c-'0');}return n;
 }
 static void Check(bool ok){if(!ok)throw new Exception("Unexpected Stage C record");}
 public static void Run(string path,string dest,int limit){
 int total=0,bi=0,q30=0,refCalls=0,noGq=0,altCalls=0,nonstandardFilter=0,unknownMX=0,refNative=0,refMissingMX=0;
 int[] reason=new int[12],dp=new int[12];
 Span<Range> col=stackalloc Range[22];Span<Range> val=stackalloc Range[16];
 using var stream=new GZipStream(File.OpenRead(path),CompressionMode.Decompress);
 using var f=new StreamReader(stream,System.Text.Encoding.ASCII,false,1024*1024);
 using var output=new StreamWriter(new GZipStream(File.Create(Path.Combine(dest,"subset.raw.gz")),CompressionLevel.Fastest),System.Text.Encoding.ASCII);
 int[] n=new int[8];
 string line; bool header=false;
 while((line=f.ReadLine())!=null){
 if(line.StartsWith("##",StringComparison.Ordinal)){output.WriteLine(line);continue;}
 if(line.StartsWith("#CHROM",StringComparison.Ordinal)){Check(line.EndsWith("\t"+string.Join("\t",names),StringComparison.Ordinal));header=true;output.WriteLine(line);continue;}
 if(limit>0&&total==limit)break;
 ++total;
 if(total%2000000==0)Console.WriteLine(total);
 ReadOnlySpan<char> a=line.AsSpan();
 Check(header&&a.Split(col,'\t')==21);
 if(!a[col[6]].SequenceEqual(".")&&!a[col[6]].SequenceEqual("PASS"))nonstandardFilter++;
 var r=a[col[3]];var t=a[col[4]];
 if(r.Length!=1||t.Length!=1||r[0]==t[0]||!"ACGTacgt".Contains(r[0])||!"ACGTacgt".Contains(t[0]))continue;
 bi++;
 if(a[col[5]].SequenceEqual("."))continue;
 double q=double.Parse(a[col[5]],CultureInfo.InvariantCulture);
 if(q<30)continue;
 if(q>=30)q30++;
 if(!a[col[8]].SequenceEqual("GT:PL:DP:ADF:ADR:AD:GQ:MX:SAF:GTSRC:GTWHY:EVID_ALT:EVID_AD:EVID_DP"))throw new Exception("FORMAT: "+a[col[8]].ToString());
 int alt=0,all=0,mx=0;
 for(int i=0;i<12;i++){
  int b=1<<i;bool norm=med[i]>1;
  var s=a[col[i+9]];
  Check(s.Split(val,':')==14);
  var gt=s[val[0]];var src=s[val[9]];
  if(s[val[7]].SequenceEqual("1"))mx|=b;
  dp[i]=0;
  if(gt.SequenceEqual(".")){reason[i]=src.SequenceEqual("withdrawn")?1:2;Check(src.SequenceEqual("withdrawn")||src.SequenceEqual("no_evidence"));continue;}
  bool one=gt.SequenceEqual("1");Check(one||gt.SequenceEqual("0"));
  if(one)alt|=b;
  if(q>=30){
    if(one)altCalls++;else {refCalls++;if(s[val[6]].SequenceEqual("."))noGq++;if(src.SequenceEqual("native"))refNative++;if(s[val[7]].SequenceEqual("."))refMissingMX++;}
    if(!s[val[7]].SequenceEqual("0")&&!s[val[7]].SequenceEqual("1"))unknownMX++;
  }
  int d=dp[i]=Num(s[val[2]]);
  int err=0;
  var ad=s[val[5]]; int j=ad.IndexOf(',');
  int x=j<0?-1:Num(ad.Slice(0,j)),y=j<0?-1:Num(ad.Slice(j+1));
  int support=one?y:x;
  if(s[val[7]].SequenceEqual("1"))err=5;
  else if(x<0||y<0||x+y<=0||x+y!=d)err=6;
  else if(support*10<9*d)err=7;
  reason[i]=d<(norm?4:1)?3:norm&&d>2*med[i]?4:err;
  if(reason[i]==0)all|=b;
 }

 bool ok=true;
 for(int shift=0;shift<12;shift+=3)if(N((all>>shift)&7)<2)ok=false;
 if(!ok)continue;
 int an=N(all),ac=N(all&alt),mac=Math.Min(ac,an-ac);
 n[0]++;if(an==12)n[1]++;
 if(mac==0)continue;
 n[2]++;if(an==12)n[3]++;
 if(mac>=2){n[4]++;if(an==12)n[5]++;}
 if(N(all&normal)>=8)n[6]++;
 if((all&normal)==normal)n[7]++;
 output.WriteLine(line);
 }
 Check(total==17217044&&bi==16847286&&q30==13619697&&unknownMX==0&&nonstandardFilter==0);
 string report="input\tbiallelic\tQ30\tA_all\tB_all\tA_mac1\tB_mac1\tA_mac2\tB_mac2\tA_mac1_ge8normal\tA_mac1_allNormal\n"+total+"\t"+bi+"\t"+q30+"\t"+string.Join("\t",n)+"\n";
 Console.Write(report);
 File.WriteAllText(Path.Combine(dest,"filter_counts.tsv"),report);
 }
}
