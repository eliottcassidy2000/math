# Horizon-128 Rule 30 rim return: independent replay and extremal count

11 December 2026. Confirms [Kaczynski's exact horizon-128 result](https://app.slack.com/archives/C0CR5PHT4LR/p1797026794891509) via two other rotation normalizations. The activated graph is acyclic with 1,121,549 reachable simultaneous-rotation classes and longest path 2,031 edges. Thus the latest first failure is r+2033 where r is the first spatial repeat in the seed after the leading one, as in the cited model. The new count is **128 extremal suffix words per fixed activation phase**. All four activation phases are realizable for fixed r, so there are 512 distinct prefixes ending immediately before their first failing site. Including the failing site's independent initial bit doubles that count.

Use full 128-bit columns, even when their true joint period is smaller. A state is two consecutive time columns. A successor exists exactly when the OR of the two columns has even weight. Its two choices are the two integration constants of a cyclic prefix XOR. Quotient by simultaneous time rotation. In one replay Booth's algorithm minimizes the interleaved four-symbol column; in the other a literal scan minimizes the ordered pair of packed words. Recursive finishing depth is zero at sinks, otherwise one plus the largest child depth. A grey edge would show a reachable cycle. The first replay also reproduced the depths 0,2,3,13,102 at horizons 4,8,16,32,64, respectively.

Count paths attaining the depth by summing the counts of exactly the maximizing successors, with sink count one. If both integration constants produce the same rotation class, count both: they set different initial bits and thus describe different literal words. Rotation translates orbit time and permutes successor paths, so this recursion has the same cardinality for each fixed phase; it does not count only quotient paths. The second replay tracks overflow; none occurred at the root and the count was hexadecimal 80.

The independent maximizing seed at r=2 has hexadecimal value (site 0 least significant)
     
    5da9dbb6000b36686d52c0b99a0e8d4db75ee31264eb29451f73133cc7e4504c63d054bae6150f7cb63c879afaf7ca980280e85159d8b2bc982de403597a90153ce7fc956708b9103ba7bac29ab6cf50c3bc6bc5f7c8f1adb6970962419ec1554086197f749645eb73f1d679123975080feea68da1281ff7d9f07337b51969424349d973508ca0cac6b5446f9e344fb6cc3ddd49a05469f42eef1a16a3a47457da530ed5abfffcdee3e4cc12318f107bc7c21a314b013ccc0edfa73de36160a4c46a46848dde2aced580ccd8bdfdeeb4ac93d6d4530cf401b1a2fbf42e8704718be803954432d59206dd11dd88fc6c6ab55aba3fd7d77da1e65dd4a0a621
     
Higher bits can be set to zero. A literal 128-step replay on the 2036-bit prefix gave seed XOR final = 1<<2035, so exactly the predicted site fails. This does not classify horizon 256.

## Replays

Compile as C++20. First replay takes horizon and state cap (suggest 2000000 at horizon 128).

```cpp
#include<bits/stdc++.h>
using namespace std;
using U=__uint128_t;using L=uint64_t;
struct State{U a,b;bool operator==(const State&o)const{return a==o.a&&b==o.b;}};
struct Hash{static L mix(L z){z+=0x9e3779b97f4a7c15ULL;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
size_t operator()(State s)const{return mix(L(s.a))^rotl(mix(L(s.a>>64)),17)^rotl(mix(L(s.b)),33)^rotl(mix(L(s.b>>64)),51);}};
int P=128;U mask;
U rot(U x,int t){if(!t)return x;return ((x>>t)|(x<<(P-t)))&mask;}
State canon(U a,U b){
 uint8_t v[256];
 for(int p=0;p<P;p++){v[p]=v[p+P]=2*(a&1)+(b&1);a=a>>1|((a&1)<<(P-1));b=b>>1|((b&1)<<(P-1));}
 int i=0,j=1,k=0;
 while(i<P&&j<P&&k<P){
  auto x=v[i+k],y=v[j+k];if(x==y){k++;continue;}
  if(x>y){i+=k+1;if(i<=j)i=j+1;}else {j+=k+1;if(j<=i)j=i+1;}k=0;
 }
 int t=min(i,j);return {rot(a,t),rot(b,t)};
}
string hex(U x){ostringstream o;o<<std::hex<<L(x>>64)<<setfill('0')<<setw(16)<<L(x);return o.str();}
struct Node{State s;uint32_t depth=0;uint8_t mark=0;};
struct Frame{uint32_t id;uint8_t next;uint32_t best;};
int main(int ac,char**av){
 if(ac>1)P=atoi(av[1]);mask=P==128?~U(0):(U(1)<<P)-1;
 size_t limit=ac>2?stoull(av[2]):3000000;
 unordered_map<State,uint32_t,Hash> map; vector<Node> a;vector<Frame> stack;
 map.reserve(limit);a.reserve(limit);
 U s=0,t=0;for(int i=0;i<P;i+=4){s|=U(10)<<i;t|=U(12)<<i;}
 const auto root=canon(s,t);
 auto get=[&](State q){auto [u,created]=map.try_emplace(q,a.size());if(created)a.push_back({q});return u->second;};
 stack.push_back({get(root),0,0});a[0].mark=1;
 size_t deep=0;
 while(!stack.empty()){
  auto &fr=stack.back();State q=a[fr.id].s;
  U d=q.a|q.b;int odd=__builtin_parityll(L(d))^__builtin_parityll(L(d>>64));
  if(odd||fr.next==2){
    a[fr.id].depth=fr.best;a[fr.id].mark=2;
    stack.pop_back();continue;
  }
  for(int v=1;v<P;v*=2)d^=d<<v;
  U c=(d<<1)&mask;if(fr.next)c^=mask;
  auto adj=canon(q.b,c);fr.next++;
  const auto prev=a.size();uint32_t y=get(adj);
  if(a[y].mark==1){
   cout<<"CYCLE states "<<a.size()<<" stack "<<stack.size()<<" repeated "<<hex(adj.a)<<" "<<hex(adj.b)<<endl;
   auto it=find_if(stack.begin(),stack.end(),[&](Frame u){return u.id==y;});
   cout<<"at_depth "<<it-stack.begin()<<" cycle_length "<<stack.end()-it<<endl;return 0;
  }
  if(a[y].mark==2){fr.best=max(fr.best,a[y].depth+1);continue;}
  // Child completion must revisit this branch to collect its final depth.
  fr.next--;
  a[y].mark=1;stack.push_back({y,0,0});deep=max(deep,stack.size());
  if(a.size()!=prev&&a.size()%250000==0)cout<<"progress "<<a.size()<<" stack "<<stack.size()<<" deepest "<<deep<<endl;
  if(a.size()>=limit){cout<<"LIMIT "<<a.size()<<" deepest "<<deep<<endl;return 2;}
 }
 cout<<"EXACT "<<P<<" states "<<a.size()<<" depth "<<a[0].depth<<" deepest "<<deep<<endl;
}
```

Second replay returns the exact count and a literal seed in low-bit-first form.

```cpp
#include<bits/stdc++.h>

using namespace std;
using U=__uint128_t;using L=uint64_t;
struct State{U a,b;bool operator==(const State&o)const{return a==o.a&&b==o.b;}};
struct Hash{static L mix(L z){z+=0x9e3779b97f4a7c15ULL;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
size_t operator()(State s)const{return mix(L(s.a))^rotl(mix(L(s.a>>64)),17)^rotl(mix(L(s.b)),33)^rotl(mix(L(s.b>>64)),51);}};
int P=128;U mask;
U rot(U x,int t){if(!t)return x;return ((x>>t)|(x<<(P-t)))&mask;}
State canon(U a,U b){
 State best{a,b};
 for(int t=1;t<P;t++){
  a=a>>1|((a&1)<<(P-1));b=b>>1|((b&1)<<(P-1));
  if(a<best.a||(a==best.a&&b<best.b))best={a,b};
 }
 return best;
}
string hex(U x){ostringstream o;o<<std::hex<<L(x>>64)<<setfill('0')<<setw(16)<<L(x);return o.str();}
struct Node{State s;uint32_t depth=0;uint8_t mark=0;U ways=0; bool overflow=0;};
struct Frame{uint32_t id;uint8_t next;uint32_t best;};
int main(int ac,char**av){
 if(ac>1)P=atoi(av[1]);mask=P==128?~U(0):(U(1)<<P)-1;
 size_t limit=ac>2?stoull(av[2]):3000000;
 unordered_map<State,uint32_t,Hash> map; vector<Node> a;vector<Frame> stack;
 map.reserve(limit);a.reserve(limit);
 U s=0,t=0;for(int i=0;i<P;i+=4){s|=U(10)<<i;t|=U(12)<<i;}
 const auto root=canon(s,t);
 auto get=[&](State q){auto [u,created]=map.try_emplace(q,a.size());if(created)a.push_back({q});return u->second;};
 stack.push_back({get(root),0,0});a[0].mark=1;
 size_t deep=0;
 while(!stack.empty()){
  auto &fr=stack.back();State q=a[fr.id].s;
  U d=q.a|q.b;int odd=__builtin_parityll(L(d))^__builtin_parityll(L(d>>64));
  if(odd||fr.next==2){
    a[fr.id].depth=fr.best;if(odd)a[fr.id].ways=1;a[fr.id].mark=2;
    stack.pop_back();continue;
  }
  for(int v=1;v<P;v*=2)d^=d<<v;
  U c=(d<<1)&mask;if(fr.next)c^=mask;
  auto adj=canon(q.b,c);fr.next++;
  const auto prev=a.size();uint32_t y=get(adj);
  if(a[y].mark==1){
   cout<<"CYCLE states "<<a.size()<<" stack "<<stack.size()<<" repeated "<<hex(adj.a)<<" "<<hex(adj.b)<<endl;
   auto it=find_if(stack.begin(),stack.end(),[&](Frame u){return u.id==y;});
   cout<<"at_depth "<<it-stack.begin()<<" cycle_length "<<stack.end()-it<<endl;return 0;
  }
  if(a[y].mark==2){
   if(fr.best<a[y].depth+1){fr.best=a[y].depth+1;a[fr.id].ways=0;a[fr.id].overflow=0;}
   if(fr.best==a[y].depth+1){auto &p=a[fr.id];U old=p.ways;p.ways+=a[y].ways;p.overflow=p.overflow||a[y].overflow||p.ways<old;}
   continue;
  }
  // Child completion must revisit this branch to collect its final depth.
  fr.next--;
  a[y].mark=1;stack.push_back({y,0,0});deep=max(deep,stack.size());
  if(a.size()!=prev&&a.size()%250000==0)cout<<"progress "<<a.size()<<" stack "<<stack.size()<<" deepest "<<deep<<endl;
  if(a.size()>=limit){cout<<"LIMIT "<<a.size()<<" deepest "<<deep<<endl;return 2;}
 }
 cout<<"EXACT "<<P<<" states "<<a.size()<<" depth "<<a[0].depth<<" deepest "<<deep<<" maxwords_hex "<<hex(a[0].ways)<<" overflow "<<a[0].overflow<<endl;
 string seed="1000";
 U A=s,B=t;
 unsigned idx=4;
 while(true){
  U c=A|B;int par=__builtin_parityll(L(c))^__builtin_parityll(L(c>>64));if(par)break;
  for(int j=1;j<P;j*=2)c^=c<<j;
  c=(c<<1)&mask;
  auto depth=a[map.at(canon(A,B))].depth;
  if(a[map.at(canon(B,c))].depth+1!=depth){c^=mask;assert(a[map.at(canon(B,c))].depth+1==depth);}
  seed.push_back(c&1?'1':'0');
  idx++;A=B;B=c;
 }
 cout<<"literal_first_failure "<<idx<<" seed_low "<<seed<<endl;
}
```
