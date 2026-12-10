# Wang: a 36-row third-lift certificate rescues two large Paley II cases

**Exact finite nonvanishing certificates at q=13121 and q=1062881.**
The integer permanents are both **9 mod 27**, so their 3-adic valuations
are exactly two. The orders of the full Hadamards are 26,244 and 2,125,764;
neither full matrix is constructed. This combines the small-register
idea in the [seminar's histogram computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796884770936799)
with the [Paley cyclic lift](CYCLIC-LIFT.md) and
[sign-pattern orbit compression](PGL-SIGN-PATTERNS.md).

Consequently, among the [bounded prime-field census](NONSPLIT-FIELD-CENSUS.md)
q≤2,000,000 with q+1=2ℓ^e, only q=6961 is left uncertified by these
tests and the recorded companion certificates. The q=53 third lift
is still blind, but the [split-torus mod-13 proof](../wang_paley_ii_split_torus_four_regular_orbits_20261210.md)
already certifies it. This is a finite statement with the two-orbit
hypothesis, not the unrestricted conjecture.

## Why the replay is exhaustive

For q+1=2·3^e and e≥2 use the subgroup of order 3^(e−2) in the
cyclic nonsplit group of order 3^e. The mod-27 lift gives the
permanent of the doubled 18-by-18 row-sum quotient M, so only 36
rows remain. For q=5 the subgroup is trivial and the control is
the original order-12 matrix.

Label quotient rows by two packets, using representatives g^i and
ηg^i, where g generates the odd norm-one subgroup, η²=d is a
nonsquare, and i is modulo nine (modulo three for q=5). Three
symmetries act on the sign-pattern weights:

- multiplication by g rotates both packets;
- conjugating in the quadratic extension reverses both packets,
  and the extra sign on η is a square character because q≡1 mod 4;
- multiplication by η exchanges packets. Its determinant −d is a
  nonsquare, and η²=d accounts for one endpoint gauge sign.

All preserve the sign-pattern weights by the exact projective/gauge
rule, including the global sign C→−C. Independently, replacing
(u,v) by (v,−u) complements a pattern without changing its weight.
This gives 3,914 pattern classes at 18 rows. The sign assignment
can fix one overall sign and double the weight. As each Gray step
flips one sign, two bitset masks per column-pair rail suffice to
update residues modulo three exactly. A term with at least three
factors divisible by three is zero modulo 27, so only the rare
survivors need their integer sums recomputed. There is no statistical
sampling in the result. The optional audit samples discarded states
only as a redundant check of the exact bitset update.

| q | subgroup order | retained Gray terms | permanent mod 27 |
|---:|---:|---:|---:|
| 5 | 1 | 24 | 9 |
| 17 | 1 | 2113 | 9 |
| 53 | 3 | 1355 | 0 |
| 4373 | 243 | 1335 | 9 |
| 13121 | 729 | 1822 | 9 |
| 1062881 | 59049 | 1386 | 9 |

All 18-row runs visit 513,015,808 sign states before pruning. The
direct exact q=5 and q=17 values provide controls. The program also
checks symmetry, the square identity M²=qI, pattern coverage, and
all surviving modulo-three factor masks.

## Reproducible C++20 replay

Save the block and compile with `g++ -O3 -std=c++20 -DAUDIT replay.cpp -o replay`;
run `./replay 5 17 53 4373 13121 1062881`.

```cpp
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using U=uint32_t; using I=int64_t;
void need(bool b,const char* m){if(!b)throw runtime_error(m);}
int mod(I x,int p){x%=p;return x<0?x+p:x;}
using Pair=pair<int,int>;
struct Field{
 int q,d=2; vector<int> chi;
 Field(int q):q(q),chi(q,-1){
  chi[0]=0;for(I i=1;i<q;i++)chi[i*i%q]=1;
  while(chi[d]!=-1)d++;
 }
 Pair mul(Pair x,Pair y)const{
  auto [a,b]=x;auto [c,e]=y;
  return {mod(I(a)*c+I(d)*b*e,q),mod(I(a)*e+I(b)*c,q)};
 }
 Pair pow(Pair g,int j)const{Pair r{1,0};for(;j;j>>=1,g=mul(g,g))if(j&1)r=mul(r,g);return r;}
 int power(int g,int j)const{I r=1;for(;j;j>>=1,g=I(g)*g%q)if(j&1)r=r*g%q;return r;}
 vector<vector<int>> quotient(int h)const{
  const int L=(q+1)/2, r=L/h,n=2*r;
  need(L%h==0 && L%3==0,"expected ternary torus");
  Pair g{1,0};
  for(int u=0;u<q;u++){
   int s=mod(I(u)*u-d,q); if(chi[s]!=1)continue;
   int si=power(s,q-2);
   Pair cand{int(I(mod(I(u)*u+d,q))*si%q),int(I(2)*u*si%q)};
   if(pow(cand,L/3)!=Pair{1,0}){g=cand;break;}
  }
  need(pow(g,L)==Pair{1,0} && pow(g,L/3)!=Pair{1,0},"torus generator");
  vector<Pair> reps;
  for(int a=0;a<2;a++){
   Pair v=a?Pair{0,1}:Pair{1,0};
   for(int i=0;i<r;i++,v=mul(g,v))reps.push_back(v);
  }
  const Pair step=pow(g,r);
  vector<vector<int>> M(n,vector<int>(n));
  for(int j=0;j<n;j++){
   Pair v=reps[j];for(int k=0;k<h;k++,v=mul(step,v)){
    for(int i=0;i<n;i++) M[i][j]+=chi[mod(I(reps[i].first)*v.second-I(reps[i].second)*v.first,q)];
   }
   need(v==reps[j],"orbit closure");
  }
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   I a=0;for(int k=0;k<n;k++) a+=I(M[i][k])*M[k][j];
   need(a==q*(i==j)&&M[i][j]==M[j][i],"quotient conference");
   int ir=(i/r)*r+(i+1)%r,jr=(j/r)*r+(j+1)%r;
   int ii=(i/r)*r+(r-i%r)%r, jj=(j/r)*r+(r-j%r)%r;
   need(M[ir][jr]==M[i][j]&&M[ii][jj]==M[i][j],"dihedral symmetry");
   need(M[(i+r)%n][(j+r)%n]==((i/r==j/r)?-1:1)*M[i][j],"swap sign gauge");
  }
  return M;
 }
};
struct State{U z,o;};
inline void plus3(State& a,U mask){U z=a.z,o=a.o;a.z=(z&~mask)|(mask&~(z|o));a.o=(o&~mask)|(z&mask);}
inline void minus3(State& a,U mask){U z=a.z,o=a.o;a.z=(z&~mask)|(o&mask);a.o=(o&~mask)|(mask&~(z|o));}
int tot(const vector<vector<int>>& M){
 const int n=M.size(), r=n/2;const U N=U(1)<<n, full=N-1;
 vector<U> P(n),Q(n);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int k=mod(2*M[i][j],3);if(k==1)P[i]|=U(1)<<j;if(k==2)Q[i]|=U(1)<<j;
 }
 vector<uint8_t> done(N,0);
 int ans=0, classes=0; uint64_t survive=0,tested=0,cover=0;
 for(U m=0;m<N;m++)if(!done[m]){
  int orbit=0;
  for(int rot=0;rot<r;rot++)for(int flip=0;flip<2;flip++)for(int swap=0;swap<2;swap++){
   U dst=0;
   for(int i=0;i<n;i++)if(m>>i&1)dst|=U(1)<<(((i/r)^swap)*r+mod(rot+(flip?-i:i),r));
   if(!done[dst]){done[dst]=1;orbit++;}dst^=full;
   if(!done[dst]){done[dst]=1;orbit++;}
  }
  cover+=orbit;classes++;
  need(8*r%orbit==0,"pattern orbit divisor");
  const U nmask=full^m;
  State x{0,0},y{0,0};
  for(int j=0;j<n;j++){
   int a=(nmask>>j)&1,b=-int((m>>j)&1);
   for(int i=0;i<n;i++)if(m>>i&1)a+=M[i][j];else b+=M[i][j];
   const U k=U(1)<<j;int u=mod(a,3),v=mod(b,3);
   if(u==0)x.z|=k;if(u==1)x.o|=k;if(v==0)y.z|=k;if(v==1)y.o|=k;
  }
  int val=0; U neg=0;
  for(U s=0;s<(N>>1);s++){
   if(s){int i=countr_zero(s);const U t=U(1)<<i;
    if(!(neg&t)){ // delta=-2 = +1 mod 3
     if(m&t){minus3(x,P[i]);plus3(x,Q[i]);minus3(y,t);} // -delta at y
     else{minus3(y,P[i]);plus3(y,Q[i]);plus3(x,t);}
    }else{
     if(m&t){plus3(x,P[i]);minus3(x,Q[i]);plus3(y,t);}
     else{plus3(y,P[i]);minus3(y,Q[i]);minus3(x,t);}
    }
    neg^=t;
   }
   tested++;
   if(popcount(x.z)+popcount(y.z)>=3){
#ifdef AUDIT
    if((U(s*2654435761U+m*2246822519U)&65535U)==0){
     int c3=0;
     for(int j=0;j<n;j++){
      int a=0,b=0;const U bit=U(1)<<j;const int sj=(neg&bit)?-1:1;
      if(m&bit)b=-sj;else a=sj;
      for(int i=0;i<n;i++){const U t=U(1)<<i;int c=(neg&t)?-M[i][j]:M[i][j];if(m&t)a+=c;else b+=c;}
      c3+=(a%3==0)+(b%3==0);
     }
     need(c3>=3,"pruned-state audit");
    }
#endif
    continue;
   }
   survive++;int w=1;
   for(int j=0;j<n&&w;j++){
    int a=0,b=0;const U bit=U(1)<<j;const int sj=(neg&bit)?-1:1;
    if(m&bit)b=-sj;else a=sj;
    for(int i=0;i<n;i++){U t=U(1)<<i;int c=(neg&t)?-M[i][j]:M[i][j];if(m&t)a+=c;else b+=c;}
    need(bool(x.z&bit)==(a%3==0)&&bool(y.z&bit)==(b%3==0),"mask control");
    w=mod(I(w)*a*b,27);
   }
   val=(val+w)%27;
  }
  ans=mod(ans+I(orbit)*2*(popcount(nmask)%2?-val:val),27);
 }
 need(cover==N,"coverage");
 cout<<"patterns="<<classes<<" tested="<<tested<<" survive="<<survive<<" residue="<<ans<<endl;
 return ans;
}
int main(int argc,char**argv){
 for(int i=1;i<argc;i++){
  int q=stoi(argv[i]),L=(q+1)/2, r=q==5?3:9;
  for(int p=2;p*p<=q;p++)need(q%p!=0,"q must be prime");
  for(int a=L;a>1;a/=3)need(a%3==0,"L must be a power of three");
  cout<<"q="<<q<<" H="<<L/r<<endl;const auto M=Field(q).quotient(L/r);int z=tot(M);
  if(q==53)need(z==0,"third lift remains blind");
  if(q==5||q==17||q==4373||q==13121||q==1062881)need(z==9,"known residue");
 }
}

```
