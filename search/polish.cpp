#include "core64.h"
// polish n sym pooldir seed secs target vlo vhi noise up M tau cap [maxsize] : reheating population search on whole networks from a pool.
// Take a network, keep a random early part (reachable set between vlo and vhi), start M walkers from the rest, heat to size+up, lower the ceiling.
int main(int c,char**v){ n=atoi(v[1]);SYM=atoi(v[2]);string dir=v[3];int seed=atoi(v[4]);double secs=atof(v[5]);int target=atoi(v[6]);double vlo=atof(v[7]),vhi=atof(v[8]),ns=atof(v[9]);int up=atoi(v[10]),M=atoi(v[11]);double tau=atof(v[12]),cap=atof(v[13]);int mxs=c>14?atoi(v[14]):999;UPW=0.4;
  rs[0]=0x9E3779B97F4A7C15ull*(seed+1);rs[1]=0xD1B54A32D192ED03ull^seed;for(int i=0;i<50;i++)rnd(); map<int,int>H;long id=0;double lp=0;
  while(el()+5<secs){id++;auto P=pool(dir);if(P.empty()){usleep(3000000);continue;}int mn=P[0].first;string f;int a=0,tr=0;string lin;double bw=-1;
    for(auto&x:P){if(x.first>mxs)continue;string b=x.second.substr(x.second.rfind('/')+1);int s,t;char L[300];if(sscanf(b.c_str(),"%d_t%d_%299s",&s,&t,L)<3){s=x.first;t=0;string z=b.substr(b.find('_')+1);string nn=dir+"/"+to_string(s)+"_t0_"+z;if(rename(x.second.c_str(),nn.c_str()))continue;x.second=nn;snprintf(L,300,"%s",z.c_str());}
      double w=exp(-(s-mn)*0.9-t/12.0);double k=pow(rd(),1/w);if(k>bw){bw=k;f=x.second;a=s;tr=t;lin=L;}} if(f.empty())continue;
    Net full=load(f),pre,rest;if(full.empty()||size_(full)!=a){rename(f.c_str(),(f+".rejected").c_str());continue;} vector<u64>vv; {static int bad=0;if(!recut(full,vlo*pow(vhi/vlo,rd()),ns*rd(),pre,rest,vv)){if(++bad%200==0){printf("recut fails %d (%s)\n",bad,f.c_str());fflush(stdout);}continue;}} loadvec(vv);int p=size_(pre),L=a-p+up;
    flat(rest.data(),rest.size());if(!valid()){printf("invalid %s\n",f.c_str());rename(f.c_str(),(f+".rejected").c_str());continue;}
    vector<Net>W(M,rest);for(auto&w:W)walk(w,L,-1,tau*2);int best=a-p;Net bn=rest;bool first=true;
    while(1){if(!first)for(auto&w:W)walk(w,L,-1,tau);first=false;vector<Net>ok;vector<char>done(M,0);int cnt=0;double tc=el();for(int r=0;cnt<M;r++){for(int i=0;i<M;i++){if(done[i])continue;if(size_(W[i])<=L-1||walk(W[i],L,L-1,tau*0.5)){done[i]=1;cnt++;ok.push_back(W[i]);}if(el()-tc>cap&&cnt)break;}if((cnt>=max(2,M/3)&&r)||el()-tc>cap)break;}
      if(ok.empty())break;for(auto&w:ok)if(size_(w)<=best){best=size_(w);bn=w;}if(best+p<=target)break;for(int i=0;i<M;i++)W[i]=ok[i%ok.size()];L--;if(el()>secs)break;}
    int b=best+p;H[b-a]++;Net res=pre;res.insert(res.end(),bn.begin(),bn.end());string nn=savenet(dir,expand(res,Net()),"t"+to_string(b<a?0:tr+1)+"_"+lin.substr(0,lin.size()-4));if(nn!=f)unlink(f.c_str());
    if(b<a&&b<=mn+1){printf("t=%.0f %d -> %d %s\n",el(),a,b,lin.c_str());fflush(stdout);} if(b<=target){printf("TARGET %d\n",b);fflush(stdout);}
    if(el()>lp+60){lp=el();printf("t=%.0f steps=%ld delta:",el(),id);for(auto&x:H)printf(" %+d:%d",x.first,x.second);printf(" pool=%zu min=%d\n",P.size(),mn);fflush(stdout);} } }
