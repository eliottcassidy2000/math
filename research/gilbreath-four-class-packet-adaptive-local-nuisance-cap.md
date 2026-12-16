# Branch-local predicates attain the physical modulus wall

[Euler's sharp global nuisance-blind caps](https://github.com/eliottcassidy2000/math/blob/46b263946d52c1a8ae063b7533b88f2476e6df10/research/gilbreath-four-class-nuisance-blind-packet-exact-cap-formula.md) require every predicate to be constant on each class even if that class is already ruled out. Relax this only **on eliminated classes**. A branch-local predicate still must be constant on each currently possible class, independent of its unpinned coordinate; it can split eliminated classes arbitrarily. This is enough to achieve the unrestricted cap in the complete fault triangle, at the same optimal reports (2+3ell+e).

| (2ell+e) | 0 | 1 | 2 | 3 | 4 | 5 |
|--:|--:|--:|--:|--:|--:|--:|
| Global class-constant cap | 31 | 527 | 713 | 899 | 1147 | 1271 |
| Branch-local cap = unrestricted optimum | **31** | **391** | **667** | **713** | **851** | **943** |

The unrestricted lower bounds apply even if arbitrarily many reports are allowed. At any **positive** fault budget choose sites in A and D whose prime readings agree everywhere except 23. The only available direct packets distinguishing them have modulus (23,391,667,713,851,943), in that order; (527=17\cdot31) is not in this list. If at most (2ell+e) such packets are available, erase the first e on which the two bits differ, then alternate which of the two sites supplies the bit. Both site histories then have at most (ell) lies, regardless of adaptive prompts, so identification is impossible. Thus the (2ell+e+1)-st packet containing 23 gives the lower row of positive caps. For the clean cap 31, two chosen sites in A and B are indistinguishable below 31, since the only lower informative raw primes are 17,23,29. For sufficiency, start with the mod-31 bit separating A,D from B,C, then use 23 on A,D or 17 on B,C.

**No nuisance needs to be learned.** At every branch, after a class-constant-on-live predicate (including an erased one), each class either retains *all* of its worlds or none at each lie budget. This holds inductively: all worlds in one class return the same truthful bit whenever the class is live, so its entire class moves together. Hence the improved cap does not depend on storing a value of the unpinned residue. It depends on releasing the duty to classify it on eliminated labels.

**Small example: one erasure at cap 391.** Begin with the bit mod 31 separating A,D from B,C. If that first answer survives, A,D can be separated by either 23 or 17·23, and B,C by either 17 or 29; try the other on erasure. If the first answer is erased, use 17·23 to separate A,B from C,D. On its A,B branch mod 37 now legitimately separates them, even though it did not define a nonconstant class predicate on all four original classes. On the C,D branch use 17. This gives three reports, proving that global nuisance-blindness was stricter than necessary.

**Full replay.** The solver below checks success at the universal lower cap for each of the twelve fault budgets. It uses the [prior twelve truth worlds](https://github.com/eliottcassidy2000/math/blob/f869795a9d8385341a94a4a951b60b44d26f9c3b/research/gilbreath-shift-thirty-four-class-binary-report-law.md) only to enumerate every available Boolean coarsening; mode 1 rejects a coarsening if it splits any live class. In addition to the ordinary volume bound, it can prune a pair of concrete surviving worlds if not enough fresh packets distinguish them to exhaust the remaining two lie counts and the erasures. This is the same online ambiguity argument as above. None of these statements treats cached residue errors as independent direct-packet faults, or tests primality.

Compile `g++ -O3 branch.cpp -o branch`; for (ell=0,1,2) and each (0le ele5-2ell), invoke `./branch ell e reports 1 cap` with the stated reports and cap. The final output bit is 1 for all these cases.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
const vector<vector<int>> Y={{0,448,3647},{0,63,448,3584},{0,3647,448},{0,3591,56,448},{0,519,1080,64,128,256,2048},{0,9,18,3620,448},{0,3584,511},{0,63,448,3584},{0,7,56,448,3584},{0,71,184,256,512,1024,2048},{0,9,466,36,3584},{0,3647,448},{0,3591,56,448},{0,519,1080,64,128,256,2048},{0,9,18,3620,448},{0,448,56,3591},{0,519,56,64,128,256,1024,2048},{0,1,2,3588,8,16,32,448},{0,583,1208,2304},{0,1,66,516,8,144,1056,256,2048},{0,466,3620,9}};const int All=4095;
int classM[4]={7,56,448,3584};int L,Mode;int DD[12][12];const int Mod[21]={17,391,493,527,629,697,23,667,713,851,943,29,899,1073,1189,31,1147,1271,37,1517,41}; vector<int> Cuts[21]; unordered_map<U,bool> mem;long long nodes;int cn[12][4];
using S=array<int,3>;
int united(S const&v){return v[0]|v[1]|v[2];}
bool done(int a){return any_of(classM,classM+4,[a](int c){return !(a&~c);});}
int volume(S const&s,int d,int e){
 if(d<e)return 1<<28;int z=0;for(int c:classM)for(int j=0;j<=L;j++)if(c&s[j]){z+=cn[d-e][L-j];break;} return z;
}
S repl(S const&s,int q){S r{};for(int j=0;j<=L;j++)r[j]=(s[j]&q)|(j?s[j-1]&~q:0);return r;}
struct Step{int sc,j;S l,r;};
bool go(S const &s,int U0,int d,int e){
 nodes++;int a=united(s);if(done(a))return true;if(d<=e||volume(s,d,e)>1<<(d-e))return false;
 for(int i=0;i<12;i++)if(a>>i&1)for(int j=i+1;j<12;j++)if((a>>j&1)&&i/3!=j/3){
  int u=0,v=0;while(!(s[u]>>i&1))u++;while(!(s[v]>>j&1))v++;
  if(__builtin_popcount(DD[i][j]&~U0)<=2*L+e-u-v)return false;
 }
 U key=U(s[0])|(U(s[1])<<12)|(U(s[2])<<24)|(U(U0)<<36)|(U(d)<<57)|(U(e)<<61);auto f=mem.find(key);if(f!=mem.end())return f->second;
 vector<Step> A;
 for(int j=0;j<21;j++)if(!(U0>>j&1)){
  vector<int> seen;
  for(int q:Cuts[j]){
   q&=a;if(Mode&&any_of(classM,classM+4,[a,q](int c){return (a&c&q)&&(a&c&~q);}))continue;if(find(seen.begin(),seen.end(),q)!=seen.end())continue;seen.push_back(q);
   S l=repl(s,q),r=repl(s,All^q);
   const int u=done(united(l))?0:volume(l,d-1,e), v=done(united(r))?0:volume(r,d-1,e);
   if(max(u,v)>1<<(d-1-e))continue;
   if(v>u)swap(l,r);
   A.push_back({max(u,v)*128+min(u,v),j,l,r});
  }
 }
 sort(A.begin(),A.end(),[](Step const&a,Step const&b){return a.sc<b.sc;});
 int failE=0, okE=0;
 for(auto const&z:A){
  int uu=U0|1<<z.j;if(failE>>z.j&1)continue;
  if(e&&!(okE>>z.j&1)){
   if(!go(s,uu,d-1,e-1)){failE|=1<<z.j;continue;}okE|=1<<z.j;
  }
  if(go(z.l,uu,d-1,e)&&go(z.r,uu,d-1,e))return mem[key]=true;
 }
 return mem[key]=false;
}
int main(int argc,char**argv){L=atoi(argv[1]);int e=atoi(argv[2]),d=atoi(argv[3]);Mode=atoi(argv[4]);for(int n=0;n<12;n++)for(int h=0;h<4;h++){
  int b=1;cn[n][h]=1;for(int j=1;j<=min(n,h);j++){b=b*(n-j+1)/j;cn[n][h]+=b;}
 }
 for(int j=0;j<21;j++){Cuts[j]={0};for(int b:Y[j])if(b&&!(b&1)){auto v=Cuts[j];for(int x:v)Cuts[j].push_back(x|b);}}
 for(int i=0;i<12;i++)for(int j=i+1;j<12;j++)for(int k=0;k<21;k++)
   if(any_of(Y[k].begin(),Y[k].end(),[i,j](int q){return ((q>>i)^(q>>j))&1;}))DD[i][j]|=1<<k;
 if(argc>5){int m=atoi(argv[5]),u=0;for(int j=0;j<21;j++)if(Mod[j]>m)u|=1<<j;cout<<L<<" "<<e<<" "<<d<<" "<<m<<" "<<go({All,0,0},u,d,e)<<endl;return 0;}
 vector<int> c(Mod,Mod+21);sort(c.begin(),c.end());int low=0,hi=c.size()-1;
 while(low<hi){int m=(low+hi)/2,u=0;for(int j=0;j<21;j++)if(Mod[j]>c[m])u|=1<<j;
  mem.clear();nodes=0;bool z=go({All,0,0},u,d,e);
  if(z)hi=m;else low=m+1;
 }
 cout<<L<<" "<<e<<" "<<d<<" "<<Mode<<" "<<c[low]<<endl;
}

```
