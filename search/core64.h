// Sorting-network local search. State: always-valid network = fixed prefix + gene list.
// Gene = comparator, or (SYM) a mirror pair {(i,j),(n-1-j,n-1-i)}.
// Moves: delete k genes, then use a failing 0-1 vector to enumerate every single insertion that repairs it.
#include <immintrin.h>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <tuple>
#include <array>
#include <string>
#include <algorithm>
#include <map>
#include <set>
#include <chrono>
#include <fstream>
#include <sstream>
#include <iostream>
using namespace std;
typedef uint32_t u32; typedef uint64_t u64; typedef unsigned char u8;
static int n; static bool SYM;
struct G{u8 a,b;};
static inline G mir(G g){return G{(u8)(n-1-g.b),(u8)(n-1-g.a)};}
static inline bool self(G g){return !SYM|| g.a+g.b==n-1;}
static inline int wt(G g){return self(g)?1:2;}
static inline G canon(G g){ if(SYM){G m=mir(g); if(m.a<g.a) return m;} return g;}
static u64 rs[2];
static inline u64 rnd(){u64 a=rs[0],b=rs[1];rs[0]=b;a^=a<<23;rs[1]=a^b^(a>>17)^(b>>26);return rs[1]+b;}
static inline u64 rn(u64 m){return (u64)(((rnd()>>32)*(u64)m)>>32);}
static inline double rd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static u64 gm[48]; // wires touched by gene as mask computed on the fly
static inline u64 tmask(G g){u64 m=(1ull<<g.a)|(1ull<<g.b); if(SYM){G k=mir(g);m|=(1ull<<k.a)|(1ull<<k.b);}return m;}
static inline u64 app1(u64 x,int a,int b){u64 t=(x>>a)&~(x>>b)&1ull; return x^((t<<a)|(t<<b));}
static inline u64 app(u64 x,G g){x=app1(x,g.a,g.b); if(!self(g)){G m=mir(g);x=app1(x,m.a,m.b);}return x;}
static inline bool sorted_(u64 x){ // zeros low, ones high
  u64 full=n==64?~0ull:((1ull<<n)-1); u64 y=(~x)&full; return (y&(y+1))==0;}
// ---- test vectors
static int K; static __m512i *V; // V[k*32+w]
static u64 NV; static vector<u64> vec;
static u64 sig(u64 x){u64 y=0;for(int i=0;i<n;i++)if(!((x>>i)&1))y|=1ull<<(n-1-i);return y;}

typedef vector<G> Net;
#define VS 96
static void setvec(){ NV=vec.size();K=(int)max<u64>(1,(NV+511)/512); if(V)free(V);V=(__m512i*)aligned_alloc(64,(size_t)K*VS*64);memset(V,0,(size_t)K*VS*64);
  for(u64 i=0;i<NV;i++){u64*p=(u64*)&V[(i>>9)*VS];int o=i&511;int c=__builtin_popcountll(vec[i]);for(int w=0;w<n;w++){if((vec[i]>>w)&1)p[w*8+(o>>6)]|=1ull<<(o&63);if(w>=n-c)p[(48+w)*8+(o>>6)]|=1ull<<(o&63);}} }
static void swapvec(u64 i,u64 j){ if(i==j)return; u64 d=vec[i]^vec[j]; int ci=__builtin_popcountll(vec[i]),cj=__builtin_popcountll(vec[j]);if(ci>cj)swap(ci,cj); u64*p=(u64*)&V[(i>>9)*VS],*q=(u64*)&V[(j>>9)*VS];int o=i&511,r=j&511; swap(vec[i],vec[j]);
  while(d){int w=__builtin_ctzll(d);d&=d-1;p[w*8+(o>>6)]^=1ull<<(o&63);q[w*8+(r>>6)]^=1ull<<(r&63);}
  for(int w=n-cj;w<n-ci;w++){p[(48+w)*8+(o>>6)]^=1ull<<(o&63);q[(48+w)*8+(r>>6)]^=1ull<<(r&63);} }
static u8 ca[1400],cb[1400];static int nc;static short gc[1200]; // gc[g]=first comparator of gene g
static void flat(const G*g,int m){nc=0;for(int i=0;i<m;i++){gc[i]=nc;ca[nc]=g[i].a;cb[nc++]=g[i].b;if(!self(g[i])){G k=mir(g[i]);ca[nc]=k.a;cb[nc++]=k.b;}}gc[m]=nc;}
static inline __m512i block(int k){ __m512i s[48]; const __m512i*v=V+(size_t)k*VS; for(int w=0;w<n;w++)s[w]=_mm512_load_si512(v+w);
  for(int c=0;c<nc;c++){__m512i x=s[ca[c]],y=s[cb[c]];s[ca[c]]=_mm512_and_si512(x,y);s[cb[c]]=_mm512_or_si512(x,y);}
  __m512i f=_mm512_setzero_si512();for(int w=0;w+1<n;w++)f=_mm512_ternarylogic_epi64(f,s[w],s[w+1],0xF4); return f;}
static int fk; static u64 fm[8];
static bool validfrom(int k0){ for(int k=k0;k<K;k++){__m512i f=block(k); if(_mm512_test_epi64_mask(f,f)){_mm512_storeu_si512(fm,f);fk=k;return false;}}return true;}
static int KH=1<<30; // number of leading blocks used by valid(); the rest is only checked by fullvalid()
static int DMAX=1<<30; // depth limit (ASAP) for the tested part of the network
static inline bool depthok(){ if(DMAX>=1000)return true; u8 d[64]={0}; for(int c=0;c<nc;c++){int k=max(d[ca[c]],d[cb[c]])+1; if(k>DMAX)return false; d[ca[c]]=d[cb[c]]=k;} return true; }
static bool valid(){ if(!depthok()){memset(fm,0,64);fk=0;return false;} int e=min(K,KH); for(int k=0;k<e;k++){__m512i f=block(k); if(_mm512_test_epi64_mask(f,f)){_mm512_storeu_si512(fm,f);fk=k;return false;}}return true;}

static u64 pickbit(const u64*m,int k){int tot=0;for(int i=0;i<8;i++)tot+=__builtin_popcountll(m[i]);int r=rn(tot);for(int i=0;i<8;i++){int c=__builtin_popcountll(m[i]);if(r<c){u64 z=m[i];while(r--)z&=z-1;return k*512+i*64+__builtin_ctzll(z);}r-=c;}return 0;}
static u64 pickfail(){return pickbit(fm,fk);}
static inline void hot(u64 idx){ if(idx>=512&&K>1)swapvec(idx,rn(512)); }
struct C{short p;G g;int sc;};
static vector<C> cand; static G xg{0,0}; static int xp=-1,maxw=2;
static bool triv(const G*g,C c){ if(xp<0||c.g.a!=xg.a||c.g.b!=xg.b)return false; int lo=min((int)c.p,xp),hi=max((int)c.p,xp);u64 t=tmask(xg);for(int i=lo;i<hi;i++)if(tmask(g[i])&t)return false;return true;}
static inline bool empty_(__m512i x){return !_mm512_test_epi64_mask(x,x);}
static inline int pop(__m512i x){return (int)_mm512_reduce_add_epi64(_mm512_popcnt_epi64(x));}
// Net g (flattened) fails on block k. partial=false: cand = insertions that repair every failing vector of that block (up to
// cancellation, verified later). partial=true: insertions repairing one chosen failing vector, scored by how many they repair.
// Fact used: replacing input x by x with a 1 moved i->j changes the output by moving exactly one 1; M marks wires whose flip
// ends on a misplaced output position.
static bool XC=true; static u64 XCM=3; static u64 LX[1400],LY[1400];
// Up to 64 failing cases of block 0 (mask fm) are packed into one word per wire and followed forwards, then backwards.
// P6[w]/Q6[w]: flipping a 1 / a 0 on wire w at this point ends on a misplaced 1 / 0 of the output.
// A repairing gene has, on each side, an end that covers at least half of the cases, so only "heavy" wires HP x HQ are paired.
// Results are a superset of the true repairs (only up to 64 cases are looked at); validIns() decides.
static bool PICK1=true;
static int fixers(const G*g,int m,int,bool partial){ cand.clear(); const bool one=partial&&PICK1&&DMAX>=1000; double bz=-1; C bc{0,G{0,0},0}; u64 X[48],M[48],T; int ord[8],nl=0,tot=0; u64 use[8]; {int cnt[8];for(int i=0;i<8;i++){cnt[i]=__builtin_popcountll(fm[i]);if(cnt[i])ord[nl++]=i;} if(!nl)return -1;
    if(partial){for(int i=nl-1;i>0;i--)swap(ord[i],ord[rn(i+1)]);} else for(int i=1;i<nl;i++)for(int j=i;j>0&&cnt[ord[j]]>cnt[ord[j-1]];j--)swap(ord[j],ord[j-1]);
    int q=0;for(;q<nl&&tot<40;q++){u64 b=fm[ord[q]];int c=cnt[ord[q]];while(tot+c>64){b&=b-1;c--;}use[q]=b;tot+=c;} nl=q; }
  const u64 F=tot==64?~0ull:((1ull<<tot)-1); const u64*v=(const u64*)V; u64 D1=0,D2=0,D3=0;
  for(int w=0;w<n;w++){u64 x=0;int o=0;for(int q=0;q<nl;q++){x|=_pext_u64(v[w*8+ord[q]],use[q])<<o;o+=__builtin_popcountll(use[q]);if(o>63)break;}X[w]=x;}
  for(int c=0;c<nc;c++){u64 x=X[ca[c]],y=X[cb[c]];LX[c]=x;LY[c]=y;X[ca[c]]=x&y;X[cb[c]]=x|y;}
  for(int w=0;w<n;w++){T=0;int o=0;for(int q=0;q<nl;q++){T|=_pext_u64(v[(48+w)*8+ord[q]],use[q])<<o;o+=__builtin_popcountll(use[q]);if(o>63)break;}M[w]=X[w]^T;u64 z=M[w]&X[w];D3|=D2&z;D2|=D1&z;D1|=z;}
  if(!partial){ if(D3)return 0; if((!SYM||maxw<2)&&D2)return 0; }
  const bool xc=SYM&&XC&&!partial&&maxw>1&&(XCM==0||(rnd()&XCM)==0);
  const int nF=tot,thr=partial?(nF+3)/4:(nF+1)/2; u64 P6[48],Q6[48]; u64 HP=0,HQ=0; const u64 full=n==64?~0ull:((1ull<<n)-1);
  auto upd=[&](int w,u64 x){ u64 p=x&M[w],q=~x&M[w]; P6[w]=p;Q6[w]=q; HP=(HP&~(1ull<<w))|((u64)(__builtin_popcountll(p)>=thr)<<w); HQ=(HQ&~(1ull<<w))|((u64)(__builtin_popcountll(q)>=thr)<<w); };
  for(int w=0;w<n;w++)upd(w,X[w]);
  for(int p=m;p>=0;p--){
    const u64 W=p?tmask(g[p-1]):full; if(HP&&HQ&&(((HP|HQ)&W)||xc)){
      for(u64 pi=HP;pi;pi&=pi-1){ int i=__builtin_ctzll(pi); const u64 lim=(((W>>i)&1)?full:W)&~((2ull<<i)-1); u64 qs=HQ&lim; const int im=n-1-i;
        if(xc&&((HQ>>im)&1))qs|=lim&~(1ull<<im);
        for(;qs;qs&=qs-1){ int j=__builtin_ctzll(qs); const bool sf=!SYM||j==im; const int jm=n-1-j;
          if(partial){ if(!sf&&maxw<2)continue; u64 q=sf?(P6[i]&Q6[j]):((P6[i]&Q6[j])|(P6[jm]&Q6[im])); int sc=__builtin_popcountll(q); if(!sc)continue; if(one){ if((sc+0.5)*1.5<=bz)continue; double zz=(sc+0.5)*(0.5+(double)(rnd()>>40)*(1.0/16777216.0)); if(zz>bz){bz=zz;bc=C{(short)p,canon(G{(u8)i,(u8)j}),sc};} } else cand.push_back(C{(short)p,canon(G{(u8)i,(u8)j}),sc}); continue; }
          u64 miss; if(sf)miss=F&~(P6[i]&Q6[j]&~D2); else { if(maxw<2)continue; miss=(F&~((P6[i]|P6[jm])&(Q6[j]|Q6[im])))|(D2&~(P6[i]&Q6[j]&P6[jm]&Q6[im])); }
          if(miss)continue; cand.push_back(C{(short)p,canon(G{(u8)i,(u8)j}),0}); } } }
    if(p){ for(int c=gc[p]-1;c>=gc[p-1];c--){int a=ca[c],b=cb[c];u64 x=LX[c],y=LY[c],A=M[a],B=M[b];M[a]=(y&A)|(~y&B);M[b]=(x&A)|(~x&B);upd(a,x);upd(b,y);} } }
  if(one&&bz>0)cand.push_back(bc); // partial mode: only the (noisily) best candidate is returned
  if(SYM&&cand.size()>1&&!partial){ sort(cand.begin(),cand.end(),[](const C&a,const C&b){return tie(a.p,a.g.a,a.g.b)<tie(b.p,b.g.a,b.g.b);}); cand.erase(unique(cand.begin(),cand.end(),[](const C&a,const C&b){return a.p==b.p&&a.g.a==b.g.a&&a.g.b==b.g.b;}),cand.end()); }
  return cand.size(); }
static G buf[1200];
static bool validIns(const G*g,int m,C c){ memcpy(buf,g,c.p*sizeof(G));buf[c.p]=c.g;memcpy(buf+c.p+1,g+c.p,(m-c.p)*sizeof(G));flat(buf,m+1); bool ok=valid(); if(!ok)hot(pickfail());return ok;}
static int size_(const Net&g){int s=0;for(G x:g)s+=wt(x);return s;}
static void relin(Net&g){ // random topological reshuffle by adjacent commuting swaps
  int m=g.size();for(int r=0;r<3;r++)for(int i=0;i+1<m;i++)if((rnd()&1)&&!(tmask(g[i])&tmask(g[i+1])))swap(g[i],g[i+1]);}
static vector<vector<pair<int,int>>> layers(const vector<pair<int,int>>&c){vector<int>d(n,0);vector<vector<pair<int,int>>>L;for(auto&x:c){int k=max(d[x.first],d[x.second]);if((int)L.size()<=k)L.resize(k+1);L[k].push_back(x);d[x.first]=d[x.second]=k+1;}for(auto&l:L)sort(l.begin(),l.end());return L;}
static vector<pair<int,int>> readnet(const char*f,int maxl){ifstream in(f);string s;vector<pair<int,int>>r;int l=0;while(getline(in,s)){if(s.find('(')==string::npos)continue;if(l++>=maxl)break;for(char&c:s)if(!isdigit(c))c=' ';stringstream ss(s);int a,b;while(ss>>a>>b)r.push_back({a,b});}return r;}


#include <dirent.h>
#include <unistd.h>
static auto T0=chrono::steady_clock::now(); static double el(){return chrono::duration<double>(chrono::steady_clock::now()-T0).count();}
static double pup=1.0; static int slack=3; static u64 gits=0;
static double MW[8]={0.58,0.08,0.2,0.05,0.09,0,0,0}; // move weights: 1>1 2>1 2>2 3>2 3>3 4>3 4>4 5>4
static const int MK[8]={1,2,2,3,3,4,4,5},MI[8]={1,1,2,2,3,3,4,4}; static u64 mc[8],ms[8],mb_[8];
static void loadvec(vector<u64>v){ if(SYM){vector<u64>r;for(u64 x:v){u64 y=sig(x);int a=__builtin_popcountll(x),b=n-a;if(a<b||(a==b&&x<=y))r.push_back(x);}v.swap(r);}
  vec.clear();for(u64 x:v)if(!sorted_(x))vec.push_back(x); for(size_t i=vec.size();i>1;i--)swap(vec[i-1],vec[rnd()%i]); setvec();}
static void construct(Net&cur){ cur.clear(); vector<u64>S;for(int i=0;i<4000;i++)S.push_back(vec[rn(NV)]);
  while(1){flat(cur.data(),cur.size());if(valid())break;u64 f=vec[pickfail()];for(G g:cur)f=app(f,g);
    G bg{0,0};double bs=-1;for(int t=0;t<24;t++){int a=rn(n),b=rn(n);if(a==b)continue;if(a>b)swap(a,b);if(t<6){if(!((f>>a)&1)||((f>>b)&1))continue;}G g=canon(G{(u8)a,(u8)b});int h=0;for(int i=0;i<800;i++){u64 x=S[i];h+=__builtin_popcountll(x^app(x,g));}double sc=h/(double)wt(g)*(0.9+0.2*rd());if(h&&sc>bs){bs=sc;bg=g;}}
    if(bs<=0){vector<pair<int,int>>c;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)if(((f>>a)&1)&&!((f>>b)&1))c.push_back({a,b});auto q=c[rn(c.size())];bg=canon(G{(u8)q.first,(u8)q.second});}
    cur.push_back(bg);for(u64&x:S)x=app(x,bg);} }

static int HB=64; static u64 nroll=0;
static int drift(Net&cur,double tmax,double stall,double mul,int stopat){
  KH=1<<30; flat(cur.data(),cur.size()); if(!valid()){fprintf(stderr,"drift: invalid start\n");abort();}
  KH=HB; Net chk=cur; int chks=size_(cur),since=0; double every=30; // chk = last fully verified state
  // full check of cur against all cases; on failure pull failing cases into the hot blocks and roll back
  auto fullcheck=[&](int&cs)->bool{ since=0; if(K<=KH){chk=cur;chks=cs;return true;} flat(cur.data(),cur.size()); if(validfrom(KH)){chk=cur;chks=cs;every=min(3000.0,every*1.3);return true;}
    int k=fk;u64 z[8];memcpy(z,fm,64);int cnt=0;for(int i=0;i<8;i++)while(z[i]&&cnt<48){int b=__builtin_ctzll(z[i]);z[i]&=z[i]-1;swapvec(k*512+i*64+b,512+rn((KH-1)*512));cnt++;} cur=chk;cs=chks;every=max(4.0,every*0.6);nroll++;return false;};
  Net w,bst=cur; int cs=size_(cur),best=cs; double ts=el(),lastb=ts; u64 it=0; double cw[8];{double t=0;for(int i=0;i<8;i++){t+=MW[i];cw[i]=t;}for(int i=0;i<8;i++)cw[i]/=t;}
  while(1){ it++;gits++;
    if((it&255)==0){double e=el();if(e-ts>tmax||e-lastb>max(stall,mul*(lastb-ts)))break;}
    if((it&15)==0)relin(cur);
    int m=cur.size(); if(m<8){KH=1<<30;return best;}
    if((it&1023)==0&&cs+2<=best+slack){int p=rn(m+1);int a=rn(n),b=rn(n);if(a!=b){if(a>b)swap(a,b);w=cur;w.insert(w.begin()+p,canon(G{(u8)a,(u8)b}));flat(w.data(),w.size());if(valid()){cur=w;cs=size_(cur);}}continue;}
    double r=rd();int mode=0;while(mode<7&&r>cw[mode])mode++; int kd=MK[mode],ki=MI[mode]; mc[mode]++;
    int del[5];int dw=0;del[0]=rn(m);for(int i=1;i<kd;i++){int q;for(int tr=0;;tr++){if(rnd()&3){q=del[0]+(int)rn(25)-12;}else q=rn(m);if(q<0||q>=m)continue;bool bad=false;for(int j=0;j<i;j++)bad|=del[j]==q;if(bad)continue;if(tr<4&&!(tmask(cur[q])&tmask(cur[del[rn(i)]])))continue;break;}del[i]=q;}
    for(int i=0;i<kd;i++)dw+=wt(cur[del[i]]);
    w.clear();for(int i=0;i<m;i++){bool d=false;for(int j=0;j<kd;j++)d|=del[j]==i;if(!d)w.push_back(cur[i]);}
    int s=cs-dw,lim=(cs<best+slack&&(pup>=1||rd()<pup))?best+slack:cs; if(cs>best+slack)lim=cs; bool ok=false;
    if(kd==1){xg=cur[del[0]];xp=del[0];}else xp=-1;
    for(int step=0;step<=ki;step++){ flat(w.data(),w.size()); if(valid()){ok=true;break;} if(step==ki)break; if(fk){hot(pickfail());__m512i f=block(0);_mm512_storeu_si512(fm,f);fk=0;} const int k=0;
      int room=lim-s; if(room<1)break; maxw=room>=2?2:1; bool last=step==ki-1;
      if(!last){ int c=fixers(w.data(),w.size(),k,true); if(c<=0)break; int bi=0;double bs=-1;for(int i=0;i<c;i++){double z=(cand[i].sc+0.5)*(0.5+rd());if(z>bs){bs=z;bi=i;}} w.insert(w.begin()+cand[bi].p,cand[bi].g);s+=wt(cand[bi].g); }
      else { int c=fixers(w.data(),w.size(),k,false); if(c<=0)break; vector<C> q=cand; for(int i=c-1;i>0;i--)swap(q[i],q[rn(i+1)]); int tries=0;
        for(C&x:q){ if(triv(w.data(),x))continue; if(++tries>24)break; if(validIns(w.data(),w.size(),x)){w.insert(w.begin()+x.p,x.g);s+=wt(x.g);ok=true;break;}} break; } }
    if(!ok)continue; ms[mode]++; cur.swap(w); cs=s;
    since++; if(cs<best||since>=every){ if(!fullcheck(cs))continue; if(cs<best){mb_[mode]++;best=cs;lastb=el();bst=cur;if(best<=stopat)break;} else if(cs==best)bst=cur; }
  }
  KH=1<<30; cur=bst; return best; }
static double AW=1.5; // the level never falls below (best so far)+AW, so the walk is not frozen when cooling is too fast
static double UPW=0.25; // share of proposals that add one more gene than they delete
static u64 upt=0,ups=0;
// slow cooling: any valid network no larger than a slowly falling level is accepted; level goes L0 -> L1 over tmax seconds
static double TRACE=0; static int TP0=0;
static int anneal(Net&cur,double tmax,double L0,double L1,double shape,int stopat){ const double stall=1e9,mul=0; double level=L0,prog=0,tprev=el();
  KH=1<<30; flat(cur.data(),cur.size()); if(!valid()){fprintf(stderr,"drift: invalid start\n");abort();}
  KH=HB; Net chk=cur; int chks=size_(cur),since=0; double every=30; // chk = last fully verified state
  // full check of cur against all cases; on failure pull failing cases into the hot blocks and roll back
  auto fullcheck=[&](int&cs)->bool{ since=0; if(K<=KH){chk=cur;chks=cs;return true;} flat(cur.data(),cur.size()); if(validfrom(KH)){chk=cur;chks=cs;every=min(3000.0,every*1.3);return true;}
    int k=fk;u64 z[8];memcpy(z,fm,64);int cnt=0;for(int i=0;i<8;i++)while(z[i]&&cnt<48){int b=__builtin_ctzll(z[i]);z[i]&=z[i]-1;swapvec(k*512+i*64+b,512+rn((KH-1)*512));cnt++;} cur=chk;cs=chks;every=max(4.0,every*0.6);nroll++;return false;};
  Net w,bst=cur; int cs=size_(cur),best=cs; double ts=el(),lastb=ts; u64 it=0; double cw[8];{double t=0;for(int i=0;i<8;i++){t+=MW[i];cw[i]=t;}for(int i=0;i<8;i++)cw[i]/=t;}
  while(1){ it++;gits++;
    if((it&63)==0){double now=el(),dt=(now-tprev)/tmax;tprev=now; prog+=cs<=level+0.5?dt:dt*0.25; if(prog>=1||now-ts>1.8*tmax)break;level=max(L1+(L0-L1)*pow(1-prog,shape),best+AW); if(TRACE){static double lt=-1;if(now-lt>TRACE){lt=now;printf("   prog %.2f level %.1f cur %d best %d\n",prog,level+TP0,cs+TP0,best+TP0);}} }
    if((it&15)==0)relin(cur);
    int m=cur.size(); if(m<8){KH=1<<30;return best;} (void)stall;(void)mul;
    double r=rd();int mode=0;while(mode<7&&r>cw[mode])mode++; int kd=MK[mode],ki=MI[mode]; mc[mode]++; const bool up=cs+1<=level&&rd()<UPW; if(up){kd=1+(rnd()%4==0);ki=kd+1;upt++;}
    int del[5];int dw=0;del[0]=rn(m);for(int i=1;i<kd;i++){int q;for(int tr=0;;tr++){if(rnd()&3){q=del[0]+(int)rn(25)-12;}else q=rn(m);if(q<0||q>=m)continue;bool bad=false;for(int j=0;j<i;j++)bad|=del[j]==q;if(bad)continue;if(tr<4&&!(tmask(cur[q])&tmask(cur[del[rn(i)]])))continue;break;}del[i]=q;}
    for(int i=0;i<kd;i++)dw+=wt(cur[del[i]]);
    w.clear();for(int i=0;i<m;i++){bool d=false;for(int j=0;j<kd;j++)d|=del[j]==i;if(!d)w.push_back(cur[i]);}
    int s=cs-dw,lim=max(cs,(int)level); bool ok=false;
    if(kd==1&&ki==1){xg=cur[del[0]];xp=del[0];}else xp=-1;
    for(int step=0;step<=ki;step++){ flat(w.data(),w.size()); if(valid()){ok=true;break;} if(step==ki)break; if(fk){hot(pickfail());__m512i f=block(0);_mm512_storeu_si512(fm,f);fk=0;} const int k=0;
      int room=lim-s; if(room<1)break; maxw=room>=2?2:1; bool last=step==ki-1;
      if(!last){ int c=fixers(w.data(),w.size(),k,true); if(c<=0)break; int bi=0;double bs=-1;for(int i=0;i<c;i++){double z=(cand[i].sc+0.5)*(0.5+rd());if(z>bs){bs=z;bi=i;}} w.insert(w.begin()+cand[bi].p,cand[bi].g);s+=wt(cand[bi].g); }
      else { int c=fixers(w.data(),w.size(),k,false); if(c<=0)break; vector<C> q=cand; for(int i=c-1;i>0;i--)swap(q[i],q[rn(i+1)]); int tries=0;
        for(C&x:q){ if(triv(w.data(),x))continue; if(++tries>24)break; if(validIns(w.data(),w.size(),x)){w.insert(w.begin()+x.p,x.g);s+=wt(x.g);ok=true;break;}} break; } }
    if(!ok)continue; if(up)ups++;else ms[mode]++; cur.swap(w); cs=s;
    since++; if(cs<best||since>=every){ if(!fullcheck(cs))continue; if(cs<best){mb_[mode]++;best=cs;lastb=el();bst=cur;if(best<=stopat)break;} else if(cs==best)bst=cur; }
  }
  KH=1<<30; cur=bst; return best; }
// random walk among valid networks of size <= lim0; true as soon as a fully checked state of size <= goal is reached. cur must be fully valid.
static bool walk(Net&cur,int lim0,int goal,double tmax){ const int level=lim0; bool hit=false;
  KH=HB; Net chk=cur; int chks=size_(cur),since=0; double every=30; // chk = last fully verified state
  // full check of cur against all cases; on failure pull failing cases into the hot blocks and roll back
  auto fullcheck=[&](int&cs)->bool{ since=0; if(K<=KH){chk=cur;chks=cs;return true;} flat(cur.data(),cur.size()); if(validfrom(KH)){chk=cur;chks=cs;every=min(3000.0,every*1.3);return true;}
    int k=fk;u64 z[8];memcpy(z,fm,64);int cnt=0;for(int i=0;i<8;i++)while(z[i]&&cnt<48){int b=__builtin_ctzll(z[i]);z[i]&=z[i]-1;swapvec(k*512+i*64+b,512+rn((KH-1)*512));cnt++;} cur=chk;cs=chks;every=max(4.0,every*0.6);nroll++;return false;};
  Net w,bst=cur; int cs=size_(cur),best=cs; double ts=el(),lastb=ts; u64 it=0; double cw[8];{double t=0;for(int i=0;i<8;i++){t+=MW[i];cw[i]=t;}for(int i=0;i<8;i++)cw[i]/=t;}
  while(1){ it++;gits++;
    if((it&63)==0&&el()-ts>tmax)break;
    if((it&15)==0)relin(cur);
    int m=cur.size(); if(m<8){KH=1<<30;return true;}
    double r=rd();int mode=0;while(mode<7&&r>cw[mode])mode++; int kd=MK[mode],ki=MI[mode]; mc[mode]++; const bool up=cs+1<=level&&rd()<UPW; if(up){kd=1+(rnd()%4==0);ki=kd+1;upt++;}
    int del[5];int dw=0;del[0]=rn(m);for(int i=1;i<kd;i++){int q;for(int tr=0;;tr++){if(rnd()&3){q=del[0]+(int)rn(25)-12;}else q=rn(m);if(q<0||q>=m)continue;bool bad=false;for(int j=0;j<i;j++)bad|=del[j]==q;if(bad)continue;if(tr<4&&!(tmask(cur[q])&tmask(cur[del[rn(i)]])))continue;break;}del[i]=q;}
    for(int i=0;i<kd;i++)dw+=wt(cur[del[i]]);
    w.clear();for(int i=0;i<m;i++){bool d=false;for(int j=0;j<kd;j++)d|=del[j]==i;if(!d)w.push_back(cur[i]);}
    int s=cs-dw,lim=max(cs,(int)level); bool ok=false;
    if(kd==1&&ki==1){xg=cur[del[0]];xp=del[0];}else xp=-1;
    for(int step=0;step<=ki;step++){ flat(w.data(),w.size()); if(valid()){ok=true;break;} if(step==ki)break; if(fk){hot(pickfail());__m512i f=block(0);_mm512_storeu_si512(fm,f);fk=0;} const int k=0;
      int room=lim-s; if(room<1)break; maxw=room>=2?2:1; bool last=step==ki-1;
      if(!last){ int c=fixers(w.data(),w.size(),k,true); if(c<=0)break; int bi=-1; if(DMAX>=1000){double bs=-1;for(int i=0;i<c;i++){double z=(cand[i].sc+0.5)*(0.5+rd());if(z>bs){bs=z;bi=i;}}}
        else { vector<pair<double,int>> o;for(int i=0;i<c;i++)o.push_back({-(cand[i].sc+0.5)*(0.5+rd()),i});sort(o.begin(),o.end()); int m2=w.size();
          for(auto&q:o){C x=cand[q.second];memcpy(buf,w.data(),x.p*sizeof(G));buf[x.p]=x.g;memcpy(buf+x.p+1,w.data()+x.p,(m2-x.p)*sizeof(G));flat(buf,m2+1);if(depthok()){bi=q.second;break;}} }
        if(bi<0)break; w.insert(w.begin()+cand[bi].p,cand[bi].g);s+=wt(cand[bi].g); }
      else { int c=fixers(w.data(),w.size(),k,false); if(c<=0)break; vector<C> q=cand; for(int i=c-1;i>0;i--)swap(q[i],q[rn(i+1)]); int tries=0;
        for(C&x:q){ if(triv(w.data(),x))continue; if(++tries>24)break; if(validIns(w.data(),w.size(),x)){w.insert(w.begin()+x.p,x.g);s+=wt(x.g);ok=true;break;}} break; } }
    if(!ok)continue; if(up)ups++;else ms[mode]++; cur.swap(w); cs=s;
    since++; if(cs<=goal){ if(!fullcheck(cs))continue; hit=true; break; } if(since>=every)fullcheck(cs);
  }
  if(!hit)fullcheck(cs); // leaves cur fully valid
  KH=1<<30; (void)bst;(void)best;(void)lastb; return hit; }
// Soft depth: excess() = sum over comparators of (longest path through it - D)+, with wire depths PD[] left by the fixed prefix.
// walkD: random walk among valid networks of size <= lim0 that accepts depth excess Metropolis-style at temperature T; true when excess reaches 0.
static int PD[64];
static inline int excess(int D){ static int f[1400]; int d[64],b[64]={0},e=0; for(int w=0;w<n;w++)d[w]=PD[w]; for(int c=0;c<nc;c++){int k=max(d[ca[c]],d[cb[c]])+1;f[c]=k;d[ca[c]]=d[cb[c]]=k;}
  for(int c=nc-1;c>=0;c--){int k=max(b[ca[c]],b[cb[c]])+1;b[ca[c]]=b[cb[c]]=k;int x=f[c]+k-1-D;if(x>0)e+=x;} return e; }
static bool walkD(Net&cur,int lim0,int D,double T,double tmax,int&eout){ const int goal=-1; const int level=lim0; bool hit=false; int ex=(flat(cur.data(),cur.size()),excess(D));
  KH=HB; Net chk=cur; int chks=size_(cur),since=0; double every=30; // chk = last fully verified state
  // full check of cur against all cases; on failure pull failing cases into the hot blocks and roll back
  auto fullcheck=[&](int&cs)->bool{ since=0; if(K<=KH){chk=cur;chks=cs;return true;} flat(cur.data(),cur.size()); if(validfrom(KH)){chk=cur;chks=cs;every=min(3000.0,every*1.3);return true;}
    int k=fk;u64 z[8];memcpy(z,fm,64);int cnt=0;for(int i=0;i<8;i++)while(z[i]&&cnt<48){int b=__builtin_ctzll(z[i]);z[i]&=z[i]-1;swapvec(k*512+i*64+b,512+rn((KH-1)*512));cnt++;} cur=chk;cs=chks;every=max(4.0,every*0.6);nroll++;return false;};
  Net w,bst=cur; int cs=size_(cur),best=cs; double ts=el(),lastb=ts; u64 it=0; double cw[8];{double t=0;for(int i=0;i<8;i++){t+=MW[i];cw[i]=t;}for(int i=0;i<8;i++)cw[i]/=t;}
  while(1){ it++;gits++;
    if((it&63)==0&&el()-ts>tmax)break;
    if((it&15)==0)relin(cur);
    int m=cur.size(); if(m<8){KH=1<<30;return true;}
    double r=rd();int mode=0;while(mode<7&&r>cw[mode])mode++; int kd=MK[mode],ki=MI[mode]; mc[mode]++; const bool up=cs+1<=level&&rd()<UPW; if(up){kd=1+(rnd()%4==0);ki=kd+1;upt++;}
    int del[5];int dw=0;del[0]=rn(m);for(int i=1;i<kd;i++){int q;for(int tr=0;;tr++){if(rnd()&3){q=del[0]+(int)rn(25)-12;}else q=rn(m);if(q<0||q>=m)continue;bool bad=false;for(int j=0;j<i;j++)bad|=del[j]==q;if(bad)continue;if(tr<4&&!(tmask(cur[q])&tmask(cur[del[rn(i)]])))continue;break;}del[i]=q;}
    for(int i=0;i<kd;i++)dw+=wt(cur[del[i]]);
    w.clear();for(int i=0;i<m;i++){bool d=false;for(int j=0;j<kd;j++)d|=del[j]==i;if(!d)w.push_back(cur[i]);}
    int s=cs-dw,lim=max(cs,(int)level); bool ok=false;
    if(kd==1&&ki==1){xg=cur[del[0]];xp=del[0];}else xp=-1;
    for(int step=0;step<=ki;step++){ flat(w.data(),w.size()); if(valid()){ok=true;break;} if(step==ki)break; if(fk){hot(pickfail());__m512i f=block(0);_mm512_storeu_si512(fm,f);fk=0;} const int k=0;
      int room=lim-s; if(room<1)break; maxw=room>=2?2:1; bool last=step==ki-1;
      if(!last){ int c=fixers(w.data(),w.size(),k,true); if(c<=0)break; int bi=-1; if(DMAX>=1000){double bs=-1;for(int i=0;i<c;i++){double z=(cand[i].sc+0.5)*(0.5+rd());if(z>bs){bs=z;bi=i;}}}
        else { vector<pair<double,int>> o;for(int i=0;i<c;i++)o.push_back({-(cand[i].sc+0.5)*(0.5+rd()),i});sort(o.begin(),o.end()); int m2=w.size();
          for(auto&q:o){C x=cand[q.second];memcpy(buf,w.data(),x.p*sizeof(G));buf[x.p]=x.g;memcpy(buf+x.p+1,w.data()+x.p,(m2-x.p)*sizeof(G));flat(buf,m2+1);if(depthok()){bi=q.second;break;}} }
        if(bi<0)break; w.insert(w.begin()+cand[bi].p,cand[bi].g);s+=wt(cand[bi].g); }
      else { int c=fixers(w.data(),w.size(),k,false); if(c<=0)break; vector<C> q=cand; for(int i=c-1;i>0;i--)swap(q[i],q[rn(i+1)]); int tries=0;
        for(C&x:q){ if(triv(w.data(),x))continue; if(++tries>24)break; if(validIns(w.data(),w.size(),x)){w.insert(w.begin()+x.p,x.g);s+=wt(x.g);ok=true;break;}} break; } }
    if(!ok)continue; flat(w.data(),w.size()); {int ne=excess(D); if(ne>ex&&rd()>exp((ex-ne)/T))continue; ex=ne;} if(up)ups++;else ms[mode]++; cur.swap(w); cs=s;
    since++; (void)goal; if(ex==0){ if(!fullcheck(cs)){flat(cur.data(),cur.size());ex=excess(D);continue;} hit=true; break; } if(since>=every&&!fullcheck(cs)){flat(cur.data(),cur.size());ex=excess(D);}
  }
  if(!hit)fullcheck(cs); // leaves cur fully valid
  flat(cur.data(),cur.size());eout=excess(D); KH=1<<30; (void)bst;(void)best;(void)lastb; return hit; }
// Path bonus: feeding -inf into wire w removes every comparator it meets; pathmax() = most comparators removable that way (prefix included).
static u8 PA[800],PB[800]; static int PN=0;
static void setprefix(const Net&g){PN=0;for(G x:g){PA[PN]=x.a;PB[PN++]=x.b;if(!self(x)){G k=mir(x);PA[PN]=k.a;PB[PN++]=k.b;}}}
static inline int pathmax(){ int f[64]={0}; for(int c=nc-1;c>=0;c--){int t=f[ca[c]]+1;f[ca[c]]=t;f[cb[c]]=t;} for(int c=PN-1;c>=0;c--){int t=f[PA[c]]+1;f[PA[c]]=t;f[PB[c]]=t;} int m=0;for(int w=0;w<n;w++)m=max(m,f[w]);return m; }
static int energyB(const Net&g){flat(g.data(),g.size());return size_(g)-pathmax();}
// like walk(), but the ceiling and the goal apply to size - pathmax
static bool walkB(Net&cur,int lim0,int goal,double tmax){ const int level=lim0; bool hit=false; int mp=(flat(cur.data(),cur.size()),pathmax());
  KH=HB; Net chk=cur; int chks=size_(cur),since=0; double every=30; // chk = last fully verified state
  // full check of cur against all cases; on failure pull failing cases into the hot blocks and roll back
  auto fullcheck=[&](int&cs)->bool{ since=0; if(K<=KH){chk=cur;chks=cs;return true;} flat(cur.data(),cur.size()); if(validfrom(KH)){chk=cur;chks=cs;every=min(3000.0,every*1.3);return true;}
    int k=fk;u64 z[8];memcpy(z,fm,64);int cnt=0;for(int i=0;i<8;i++)while(z[i]&&cnt<48){int b=__builtin_ctzll(z[i]);z[i]&=z[i]-1;swapvec(k*512+i*64+b,512+rn((KH-1)*512));cnt++;} cur=chk;cs=chks;every=max(4.0,every*0.6);nroll++;return false;};
  Net w,bst=cur; int cs=size_(cur),best=cs; double ts=el(),lastb=ts; u64 it=0; double cw[8];{double t=0;for(int i=0;i<8;i++){t+=MW[i];cw[i]=t;}for(int i=0;i<8;i++)cw[i]/=t;}
  while(1){ it++;gits++;
    if((it&63)==0&&el()-ts>tmax)break;
    if((it&15)==0)relin(cur);
    int m=cur.size(); if(m<8){KH=1<<30;return true;}
    double r=rd();int mode=0;while(mode<7&&r>cw[mode])mode++; int kd=MK[mode],ki=MI[mode]; mc[mode]++; const bool up=cs-mp+1<=level&&rd()<UPW; if(up){kd=1+(rnd()%4==0);ki=kd+1;upt++;}
    int del[5];int dw=0;del[0]=rn(m);for(int i=1;i<kd;i++){int q;for(int tr=0;;tr++){if(rnd()&3){q=del[0]+(int)rn(25)-12;}else q=rn(m);if(q<0||q>=m)continue;bool bad=false;for(int j=0;j<i;j++)bad|=del[j]==q;if(bad)continue;if(tr<4&&!(tmask(cur[q])&tmask(cur[del[rn(i)]])))continue;break;}del[i]=q;}
    for(int i=0;i<kd;i++)dw+=wt(cur[del[i]]);
    w.clear();for(int i=0;i<m;i++){bool d=false;for(int j=0;j<kd;j++)d|=del[j]==i;if(!d)w.push_back(cur[i]);}
    int s=cs-dw,lim=max(cs,(int)level+mp+1); bool ok=false;
    if(kd==1&&ki==1){xg=cur[del[0]];xp=del[0];}else xp=-1;
    for(int step=0;step<=ki;step++){ flat(w.data(),w.size()); if(valid()){ok=true;break;} if(step==ki)break; if(fk){hot(pickfail());__m512i f=block(0);_mm512_storeu_si512(fm,f);fk=0;} const int k=0;
      int room=lim-s; if(room<1)break; maxw=room>=2?2:1; bool last=step==ki-1;
      if(!last){ int c=fixers(w.data(),w.size(),k,true); if(c<=0)break; int bi=-1; if(DMAX>=1000){double bs=-1;for(int i=0;i<c;i++){double z=(cand[i].sc+0.5)*(0.5+rd());if(z>bs){bs=z;bi=i;}}}
        else { vector<pair<double,int>> o;for(int i=0;i<c;i++)o.push_back({-(cand[i].sc+0.5)*(0.5+rd()),i});sort(o.begin(),o.end()); int m2=w.size();
          for(auto&q:o){C x=cand[q.second];memcpy(buf,w.data(),x.p*sizeof(G));buf[x.p]=x.g;memcpy(buf+x.p+1,w.data()+x.p,(m2-x.p)*sizeof(G));flat(buf,m2+1);if(depthok()){bi=q.second;break;}} }
        if(bi<0)break; w.insert(w.begin()+cand[bi].p,cand[bi].g);s+=wt(cand[bi].g); }
      else { int c=fixers(w.data(),w.size(),k,false); if(c<=0)break; vector<C> q=cand; for(int i=c-1;i>0;i--)swap(q[i],q[rn(i+1)]); int tries=0;
        for(C&x:q){ if(triv(w.data(),x))continue; if(++tries>24)break; if(validIns(w.data(),w.size(),x)){w.insert(w.begin()+x.p,x.g);s+=wt(x.g);ok=true;break;}} break; } }
    if(!ok)continue; flat(w.data(),w.size()); {int np=pathmax(); if(s-np>max((int)level,cs-mp))continue; mp=np;} if(up)ups++;else ms[mode]++; cur.swap(w); cs=s;
    since++; if(cs-mp<=goal){ if(!fullcheck(cs)){flat(cur.data(),cur.size());mp=pathmax();continue;} hit=true; break; } if(since>=every&&!fullcheck(cs)){flat(cur.data(),cur.size());mp=pathmax();}
  }
  if(!hit)fullcheck(cs); // leaves cur fully valid
  KH=1<<30; (void)bst;(void)best;(void)lastb; return hit; }
struct Comp{vector<int>c;vector<vector<u64>>S;double prod(){double t=1;for(int i=0;i<n;i++)if(c[i]==i)t*=S[i].size();return t;}
  Comp(){c.resize(n);S.resize(n);for(int i=0;i<n;i++){c[i]=i;S[i]={0ull,1ull<<i};}}
  void one(int p,int q){int a=c[p],b=c[q];if(a!=b){if(a>b)swap(a,b);vector<u64>r;r.reserve(S[a].size()*S[b].size());for(u64 x:S[a])for(u64 y:S[b])r.push_back(x|y);S[a].swap(r);vector<u64>().swap(S[b]);for(int i=0;i<n;i++)if(c[i]==b)c[i]=a;}
    vector<u64>&s=S[a];for(u64&x:s)x=app1(x,p,q);sort(s.begin(),s.end());s.erase(unique(s.begin(),s.end()),s.end());}
  double join(int p,int q){int a=c[p],b=c[q];return a==b?S[a].size():(double)S[a].size()*S[b].size();}
  void add(G g){one(g.a,g.b);if(!self(g)){G m=mir(g);one(m.a,m.b);}}
  vector<u64> all(){vector<u64>r={0};for(int i=0;i<n;i++)if(c[i]==i){vector<u64>q;q.reserve(r.size()*S[i].size());for(u64 x:r)for(u64 y:S[i])q.push_back(x|y);r.swap(q);}return r;} };
// split full gene list into prefix (few enough vectors) and rest, taking genes roughly by depth with noise
static bool recut(const Net&full,double vmax,double noise,Net&pre,Net&rest,vector<u64>&v){ int m=full.size();vector<int>d(m),wd(n,0);vector<double>key(m);
  for(int i=0;i<m;i++){u64 t=tmask(full[i]);int k=0;for(int w=0;w<n;w++)if((t>>w)&1)k=max(k,wd[w]);d[i]=k+1;for(int w=0;w<n;w++)if((t>>w)&1)wd[w]=k+1;}
  // priority topological order: key = max(own noisy depth, keys of predecessors)
  vector<double>wk(n,0);for(int i=0;i<m;i++){u64 t=tmask(full[i]);double k=d[i]+noise*rd();for(int w=0;w<n;w++)if((t>>w)&1)k=max(k,wk[w]+1e-6);key[i]=k;for(int w=0;w<n;w++)if((t>>w)&1)wk[w]=k;}
  vector<int>o(m);for(int i=0;i<m;i++)o[i]=i;stable_sort(o.begin(),o.end(),[&](int a,int b){return key[a]<key[b];});
  Comp C_;pre.clear();rest.clear();int i=0;for(;i<m&&C_.prod()>vmax;i++){G g=full[o[i]];if(C_.join(g.a,g.b)>4e6)return false;C_.add(g);pre.push_back(g);}for(;i<m;i++)rest.push_back(full[o[i]]);v=C_.all();return true;}
// random greedy prefix: score every gene by log-reduction of the reachable set per comparator, pick randomly among those near the best
static double imgratio(Comp&C_,int a,int b){ int p=C_.c[a],q=C_.c[b]; u64 A=1ull<<a,B=1ull<<b; if(p==q){auto&S=C_.S[p];size_t col=0;for(u64 x:S)if((x&A)&&!(x&B)&&binary_search(S.begin(),S.end(),x^A^B))col++;return 1-(double)col/S.size();}
  auto&X=C_.S[p];auto&Y=C_.S[q];size_t al=0,be=0;for(u64 x:X)if((x&A)&&binary_search(X.begin(),X.end(),x^A))al++;for(u64 y:Y)if(!(y&B)&&binary_search(Y.begin(),Y.end(),y|B))be++;return 1-(double)al*be/((double)X.size()*Y.size());}
static bool greedy(double vmax,double temp,Net&pre,vector<u64>&v){ Comp C_;pre.clear(); for(int i=0;i+1<n;i+=2){G g=canon(G{(u8)i,(u8)(i+1)});bool dup=false;for(G h:pre)dup|=h.a==g.a&&h.b==g.b;if(!dup){pre.push_back(g);C_.add(g);}}
  while(C_.prod()>vmax){ vector<pair<double,G>>cd;double bs=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){G g{(u8)a,(u8)b},k=canon(g);if(k.a!=g.a||k.b!=g.b)continue;double j=C_.join(a,b);if(j>2e5)continue;
        double sc=-log(imgratio(C_,a,b));if(j>4000&&C_.c[a]!=C_.c[b]&&C_.prod()>1e6)sc*=0.9;sc*=1+0.02*rd();cd.push_back({sc,g});bs=max(bs,sc);}
    if(bs<=1e-9)return false; vector<G>z;for(auto&c:cd)if(c.first>=bs*(1-temp))z.push_back(c.second); G g=z[rn(z.size())];pre.push_back(g);C_.add(g); if(pre.size()>70)return false;} v=C_.all();return true;}
static vector<pair<int,int>> expand(const Net&a,const Net&b){vector<pair<int,int>>r;for(const Net*x:{&a,&b})for(G g:*x){r.push_back({g.a,g.b});if(!self(g)){G k=mir(g);r.push_back({k.a,k.b});}}return r;}
static string savenet(const string&dir,const vector<pair<int,int>>&all,const string&tag){auto L=layers(all);string nm=dir+"/"+to_string(all.size())+"_"+tag+".txt";ofstream o(nm+".tmp");for(auto&l:L){o<<"[";for(size_t i=0;i<l.size();i++)o<<(i?",":"")<<"("<<l[i].first<<","<<l[i].second<<")";o<<"]\n";}o.close();rename((nm+".tmp").c_str(),nm.c_str());return nm;}
static Net load(const string&f){auto all=readnet(f.c_str(),1000);auto L=layers(all);Net r;if(SYM)for(auto&l:L)for(auto&c:l)if(!count(l.begin(),l.end(),make_pair(n-1-c.second,n-1-c.first)))return Net();for(auto&l:L)for(auto&c:l){G g{(u8)c.first,(u8)c.second},k=canon(g);if(k.a==g.a&&k.b==g.b)r.push_back(g);}return r;}
static vector<pair<int,string>> pool(const string&dir){vector<pair<int,string>>r;DIR*d=opendir(dir.c_str());if(!d)return r;while(auto*e=readdir(d)){string s=e->d_name;if(s.size()>4&&s.substr(s.size()-4)==".txt")r.push_back({atoi(s.c_str()),dir+"/"+s});}closedir(d);sort(r.begin(),r.end());return r;}
