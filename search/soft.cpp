#include "core64.h"
// soft n sym startfile D maxsize seed secs outdir vlo vhi slice T0 T1 : reduce depth to D while staying valid and at most maxsize comparators
static int fdep(const Net&g){vector<int>d(n,0);int mx=0;for(G x:g)for(int t=0;t<(self(x)?1:2);t++){G y=t?mir(x):x;int k=max(d[y.a],d[y.b])+1;d[y.a]=d[y.b]=k;mx=max(mx,k);}return mx;}
int main(int c,char**v){ n=atoi(v[1]);SYM=atoi(v[2]);Net start=load(v[3]);int D=atoi(v[4]),mx=atoi(v[5]),seed=atoi(v[6]);double secs=atof(v[7]);string dir=v[8];double vlo=atof(v[9]),vhi=atof(v[10]),slice=atof(v[11]),T0_=atof(v[12]),T1_=atof(v[13]);UPW=0.4;
  rs[0]=0x9E3779B97F4A7C15ull*(seed+1);rs[1]=0xD1B54A32D192ED03ull^seed;for(int i=0;i<50;i++)rnd(); if(start.empty()){puts("load failed");return 1;} Net full=start;int s0=size_(start);printf("n=%d start size=%d depth=%d -> want size<=%d depth<=%d\n",n,s0,fdep(start),mx,D); int id=0,beste=1<<30;double lp=0,tb=0; int fails=0;
  while(el()+slice<secs){ Net pre,rest;vector<u64>vv; if(!recut(full,vlo*pow(vhi/vlo,rd()),1.2*rd(),pre,rest,vv)){if(++fails>300){puts("recut keeps failing");return 1;}continue;} id++; loadvec(vv);
    for(int w=0;w<n;w++)PD[w]=0; for(G x:pre)for(int t=0;t<(self(x)?1:2);t++){G y=t?mir(x):x;PD[y.a]=PD[y.b]=max(PD[y.a],PD[y.b])+1;} bool pd=false;for(int w=0;w<n;w++)pd|=PD[w]>D;if(pd)continue;
    int ps=size_(pre),e=0;double T=T0_*pow(T1_/T0_,rd()); bool ok=walkD(rest,mx-ps,D,T,slice,e); full=pre;full.insert(full.end(),rest.begin(),rest.end());
    if(e<beste){beste=e;tb=el();printf("t=%.0f slice %d best excess %d size %d depth %d\n",el(),id,e,size_(full),fdep(full));fflush(stdout);}
    if(ok&&fdep(full)<=D){printf("HIT size %d depth %d t=%.0f\n",size_(full),fdep(full),el());fflush(stdout);savenet(dir,expand(full,Net()),"D"+to_string(fdep(full))+"_n"+to_string(n)+"_s"+to_string(seed)+"_"+to_string(id)); mx=min(mx,size_(full)-1); full=start; beste=1<<30; if(mx<s0-6)break; continue;}
    if(el()-tb>slice*25){full=start;tb=el();beste=1<<30;printf("restart t=%.0f (last excess %d)\n",el(),e);fflush(stdout);}
    if(el()>lp+60){lp=el();printf("t=%.0f slice %d excess %d size %d depth %d its=%.0fk/s\n",el(),id,e,size_(full),fdep(full),gits/1000.0/el());fflush(stdout);} } }
