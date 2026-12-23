#include "core64.h"
// pop64 n opendir seed secs target keep pooldir log M tau cap off fresh explore
// population search: M walkers under a common size ceiling; each round the ceiling drops by one, walkers that cannot get below it are
// replaced by clones of those that did. tau = seconds per walker per round (decorrelation), cap = max extra seconds per round.
int main(int c,char**v){ n=atoi(v[1]);SYM=!getenv("NOSYM");string src=v[2];int seed=atoi(v[3]);double secs=atof(v[4]);int target=atoi(v[5]),keep=atoi(v[6]);string dir=v[7],lg=v[8];int M=atoi(v[9]);double tau=atof(v[10]),cap=atof(v[11]),off=atof(v[12]),fr=atof(v[13]),ex=atof(v[14]); UPW=0.4; if(getenv("HB"))HB=atoi(getenv("HB")); const bool TRC=getenv("TR")!=nullptr;
  rs[0]=0x9E3779B97F4A7C15ull*(seed+1);rs[1]=0xD1B54A32D192ED03ull^seed;for(int i=0;i<50;i++)rnd(); int id=0;
  while(el()+30<secs){ id++; vector<string>P;{DIR*d=opendir(src.c_str());while(auto*e=readdir(d)){string s=e->d_name;if(s.size()>4&&s.substr(s.size()-4)==".txt")P.push_back(s);}closedir(d);sort(P.begin(),P.end());}
    map<string,vector<int>> S;{ifstream in(lg);string l;while(getline(in,l)){stringstream ss(l);int r;string f;if(ss>>r>>f)S[f].push_back(r);}}
    vector<string> un;for(auto&f:P)if(!S.count(f))un.push_back(f); string f; if(un.size()&&rd()<fr)f=un[rn(un.size())]; else {double b=1e18;for(auto&q:P){auto it=S.find(q);if(it==S.end())continue;auto w=it->second;sort(w.begin(),w.end());double m=0;int k=min<int>(3,w.size());for(int i=0;i<k;i++)m+=w[i];m/=k;double z=m+0.12*w.size()-ex*rd();if(z<b){b=z;f=q;}} if(f.empty())f=P[rn(P.size())];}
    Net pre=load(src+"/"+f);if(pre.empty())continue;Comp C_;for(G g:pre)C_.add(g);loadvec(C_.all());int p=size_(pre);double t0=el();
    int L=target+(int)off-p; vector<Net> W(M); for(int i=0;i<M;i++){construct(W[i]);drift(W[i],6.0,0.5,0.5,L);}
    int best=999;Net bn; for(auto&w:W){int z=size_(w);L=max(L,z);if(z<best){best=z;bn=w;}}
    double hard=0.12; while(1){ // ceiling L, goal L-1; hard = share of tau spent, grows when rounds stop being trivial
      vector<Net> ok; vector<int> pend; for(int i=0;i<M;i++){ walk(W[i],L,-1,tau*hard); pend.push_back(i); }
      double tc=el(); int need=max(2,M/3); // walk each in slices until enough reached L-1
      vector<char> done(M,0); int cnt=0; for(int round=0;cnt<M;round++){ bool any=false; for(int i=0;i<M;i++){ if(done[i])continue; if(size_(W[i])<=L-1||walk(W[i],L,L-1,max(0.2,tau*0.5))){done[i]=1;cnt++;ok.push_back(W[i]);any=true;} if(el()-tc>cap&&cnt>=1)break; } (void)any; if(cnt>=need&&(round>=1||el()-tc>cap*0.3))break; if(el()-tc>cap)break; }
      if(TRC){printf("  ceiling %d: %d/%d got below in %.1fs (t=%.0f)\n",L+p,cnt,M,el()-tc,el()-t0);fflush(stdout);}
      {double used=el()-tc; if(cnt<M||used>0.25*tau*M)hard=min(1.0,hard*2.5); else if(used>0.05*tau*M)hard=min(1.0,hard*1.5);}
      if(ok.empty())break; for(auto&w:ok){int z=size_(w);if(z<best){best=z;bn=w;}} if(best+p<=target)break;
      vector<Net> N;for(int i=0;i<M;i++)N.push_back(ok[i%ok.size()]);W.swap(N);L--; if(el()>secs)break; }
    int b=best+p; {ofstream o(lg,ios::app);o<<to_string(b)+" "+f+" "+to_string((int)(el()-t0))+"\n";} Net full=pre;full.insert(full.end(),bn.begin(),bn.end());
    if(b<=keep)savenet(dir,expand(full,Net()),"p"+to_string(seed)+"-"+to_string(id)+"-"+to_string((long)getpid()));
    printf("t=%.0f run %d: %d in %.0fs %s\n",el(),id,b,el()-t0,f.c_str());fflush(stdout); if(b<=target){printf("TARGET %d\n",b);fflush(stdout);} } }
