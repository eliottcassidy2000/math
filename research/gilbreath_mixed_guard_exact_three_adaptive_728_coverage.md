# The exact three-probe mixed binary–ternary coverage is 728

Use the [same six-deficit guard projection](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/nemenyi_gilbreath_mod6_guard_combined_coverage_crt_frontier.md) as the [700-tuple conditional bank](https://github.com/eliottcassidy2000/math/blob/71a37471f85173037b2112e18864a6613c8cae88/research/gilbreath_mixed_guard_three_adaptive_small_alphabet_700_coverage.md). Allow a weighted linear probe modulo 2 or 3 at each node, annihilating all nuisance coefficients. Optimize the number of universally safe projected tuples certified, require acceptance of the reference, and allow arbitrary joint decoding. The exact optimum with at most three adaptive reads is **728 of 2,352**, not 700. The full mixed ceiling without a read budget is 864.

Write the deficits as (a,b,c,d,e,z) at offsets (+16,+17,+40,+41,+42,+98). The attaining first probe is **a+d mod 3**. The following table specifies the rest of the tree; every unlisted second answer is rejected. The source predicate is z=1 or a=b=1 or (c in {5,6}, d=5, e=6).

| First answer | Second probe | Second answer | Third probe | Accept third answers | Count |
|---:|---|---:|---|---|---:|
| 0 | b+z mod 3 | 0 | a+e mod 3 | 0,2 | 126 |
| 0 | b+z mod 3 | 1 | a+2b mod 3 | 2 | 98 |
| 1 | a mod 2 | 0 | z mod 2 | 0 | 196 |
| 1 | a mod 2 | 1 | b+z mod 3 | 0 | 98 |
| 2 | a+z mod 3 | 0 | e mod 3 | 1,2 | 112 |
| 2 | a+z mod 3 | 1 | a+2b mod 3 | 1 | 98 |

## Exhaustiveness

All readings factor through componentwise mod-six residues. Their addresses have weights (1+[c=0])(1+[e=0]) from endpoint aliases, and an address is marked bad if any of its lifts can fail. Explicitly this happens iff z=1, or a=b=1, or d=5,e=0,c∈{0,5}. The address of the actual reference is all zero. The search enumerates the 63 nonzero binary forms and the 364 ternary forms up to nonzero scalar. Scaling a form just renames its answers. A zero form can be omitted or replaced with a nonconstant query whose answer is ignored.

For a first form and its answer, maximize over the second form. For every fixed second answer, choose the third form independently, adding the weights of its reply cells with no bad address. If the current state contains the reference, require that the zero cell of the last form be safe; nothing requires any other reply cell to be accepted. The order of these maxima and sums exactly allows adaptivity. The lower-depth cases are included by stopping at pure cells or ignoring surplus reads. The maximum obtained is 728, with per-first-answer counts 224,294,210. As an independent check, a separate direct state replay identifies the table above for this first form. This prices the supplied finite guard envelope; it is not a prime frequency or an unconditional cap.

Compile the following stand-alone checker with a C++17 compiler, for example `g++ -O3 -mpopcnt guard3.cpp -o guard3`. Run without arguments to scan all first forms (a pair of optional integer arguments selects a half-open slice). The full run prints `total 728 memo 217165`.

```cpp
#include <bits/stdc++.h>
using namespace std;
constexpr int N=27;
using B=array<uint64_t,N>;
struct HH{size_t operator()(B const& b)const{uint64_t h=0;for(auto x:b) h=(h^(x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2)));return h;}};
B bad{}, G[4], univ{};
struct Q{int q; array<int,6>w; B masks[3]{};};
vector<Q> q;
unordered_map<B,int,HH> memo;
int size(const B&s){int a=0;for(int i=0;i<N;i++)for(auto&g:G)a+=__builtin_popcountll(s[i]&g[i]);return a;}
int get(B const&s){
 bool hasbad=false;for(int i=0;i<N;i++) if(s[i]&bad[i]){hasbad=true;break;}
 int cap=size(s);if(!hasbad)return cap;if(!cap)return 0;
 auto itr=memo.find(s);if(itr!=memo.end())return itr->second;
 B bs,gs[4]; int low=N,high=0,lg=N,hg=0;
 for(int k=0;k<N;k++){bs[k]=s[k]&bad[k];if(bs[k]){low=min(low,k);high=max(high,k);}for(int t=0;t<4;t++)gs[t][k]=s[k]&G[t][k];if(gs[0][k]){lg=min(lg,k);hg=max(hg,k);}}
 bool ref=s[0]&1;int best=ref?-1:0;
 for(auto&x:q){
  int v=0;for(int b=0;b<x.q;b++){
   bool danger=false;auto& y=x.masks[b];for(int k=low;k<=high;k++)if(bs[k]&y[k]){danger=true;break;}
   if(danger){if(ref&&b==0){v=-1;break;}continue;}
   for(int k=lg;k<=hg;k++)v+=__builtin_popcountll(gs[0][k]&y[k])+__builtin_popcountll(gs[1][k]&y[k])+__builtin_popcountll(gs[2][k]&y[k])+__builtin_popcountll(gs[3][k]&y[k]);
  }
  best=max(best,v);if(best==cap)break;
 }
 memo.emplace(s,best);return best;
}
B intersect(B const&a,B const&b){B c;for(int i=0;i<N;i++)c[i]=a[i]&b[i];return c;}
int main(int argc,char**argv){
 vector<array<int,6>> rows;
 for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int c=0;c<6;c++)for(int d=0;d<6;d++)for(int e=0;e<6;e++)for(int z=0;z<2;z++){
 int n=rows.size(); auto bit=1ULL<<(n%64);int i=n/64;rows.push_back({a,b,c,d,e,z});univ[i]|=bit;
 if(z||a*b||(d==5&&e==0&&(c==0||c==5)))bad[i]|=bit;else{
 G[0][i]|=bit;if(!c)G[1][i]|=bit;if(!e)G[2][i]|=bit;if(!c&&!e)G[3][i]|=bit;
 }}
 for(int p:{2,3}){int M=1;for(int i=0;i<6;i++)M*=p;for(int u=1;u<M;u++){
  Q x;x.q=p;int t=u;for(int&j:x.w){j=t%p;t/=p;}if(*find_if(x.w.begin(),x.w.end(),[](int w){return w;})!=1)continue;
  for(int k=0;k<(int)rows.size();k++){int y=0;for(int l=0;l<6;l++)y+=rows[k][l]*x.w[l];x.masks[y%p][k/64]|=1ULL<<(k%64);}q.push_back(x);
 }}
 int start=argc>1?atoi(argv[1]):0,end=argc>2?atoi(argv[2]):q.size(),global=0;
 for(int h=start;h<end;h++){int sum=0;vector<int> bestv, bestj;
  for(int a=0;a<q[h].q;a++){
   const auto& state=q[h].masks[a];int maxv=-1,bj=-1;
   for(int j=0;j<(int)q.size();j++){int v=0;for(int b=0;b<q[j].q;b++){int c=get(intersect(state,q[j].masks[b]));if(c<0){v=-1;break;}v+=c;}if(v>maxv){maxv=v;bj=j;}}
   if(maxv<0){sum=-1;break;}sum+=maxv;bestv.push_back(maxv);bestj.push_back(bj);
  }
  if(sum>global){global=sum;cout<<"new "<<h<<" "<<q[h].q<<" ";for(auto e:q[h].w)cout<<e;cout<<" "<<sum<<" ";for(auto j:bestj)cout<<j<<" ";cout<<" (";for(auto v:bestv)cout<<v<<" ";cout<<")\n"<<flush;}
  if(h%20==0)cerr<<"done "<<h<<" memo "<<memo.size()<<" best "<<global<<"\n";
 }
 cout<<"total "<<global<<" memo "<<memo.size()<<"\n";
}

```
