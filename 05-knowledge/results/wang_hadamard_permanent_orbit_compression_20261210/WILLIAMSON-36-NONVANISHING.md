# All order-36 Williamson permanents are nonzero

The last case of the [ternary Williamson census](WILLIAMSON-36-TERNARY-FIBERS.md), normalized masks **1,2,4,8**, has permanent **4374 modulo 6561**, hence **v₃=7**. The other six had v₃=2 already. This certifies every symmetric-circulant Williamson matrix of block length nine, not every Hadamard of order 36 or the full Wang conjecture.

## Prefix orbits, without dropping suffixes

For the full Glynn sum write the signs as x=(a,b), two packets in each of a and b. The dihedral group of the nine-cycle acts on every packet simultaneously, and total sign negation commutes with this action. A symmetric circulant is fixed under simultaneous rotations and reflection. Thus for the signed summand F(a,b), one has F(ga,gb)=F(a,b). In particular

    Σ_a Σ_b F(a,b) = Σ_(prefix orbit O) |O| Σ_b F(a_O,b).

This does **not** assume a free action or discard input signs fixed by a rotation. Each suffix is kept for each prefix representative, even if a stabilizer of the prefix still acts nontrivially on it. The same formula works for the cyclic subgroup alone and was replayed that way for the exceptional case.

## Exact valuation cutoff

Build the two partial vectors A(a),B(b) by table lookup. Pack the 1 and 2 positions mod 3 of each in bit planes. The zero positions of A+B are precisely (0,0), (1,2), and (2,1), determined by bit intersection. Since HᵀH=36I, the number z of such zeros is a multiple of three. At modulus 3⁸ a prefix of orbit weight w can be skipped if z+v₃(w)≥8. All retained products and the Glynn normalization are integer computations modulo 6561.

| Normalized masks | Zero-free part | Exactly 3 zeros | Exactly 6 zeros | Permanent mod 6561 |
|---|---:|---:|---:|---:|
| 1,2,4,8 | 2187 | 2187 | 0 | 4374 |
| 1,5,6,13 | 2691 | 1944 | 0 | 4635 |
| 1,6,6,14 | 4878 | 0 | 0 | 4878 |
| 2,6,7,12 | 990 | 3645 | 0 | 4635 |
| 2,12,12,13 | 4878 | 0 | 0 | 4878 |
| 5,5,7,8 | 4878 | 0 | 0 | 4878 |
| 5,8,12,14 | 2691 | 1944 | 0 | 4635 |

The final six residues all reduce to 18 modulo 243, agreeing with the earlier ternary-image algorithm. For 1,2,4,8, the first nonzero digit needs the actual three-zero sum: it equals the zero-free contribution, rather than cancelling it. Modulo 729 both contributions are zero separately. The full order-nine rotation-only check produces the same contribution table in the exceptional case.

## Direct exact cross-check

The integer permanent of the exceptional normalized array is **−81693124141667844096**. A separate arithmetic pass using the same dihedral prefix partition, but no ternary tests and no modular pruning or modular arithmetic in the summands, returned this value. For even n, Glynn's factor 2^(-n) cancels against a factor 2 in each coordinate of Hx, so the integer formula uses products of (Hx)_i/2. In the present order-36 case these coordinates have squared norm 324. The product of the absolute values of any k of them is at most (324/k)^(k/2) by AM–GM. This is increasing for 1≤k≤36, and at most 3^36 < 2^58. Thus signed 64-bit multiplication suffices for each partial product. The absolute sum over all original signs is at most 2^36·3^36 < 2^94, so the accumulator is safe in signed 128-bit arithmetic. Reduction of the reported integer agrees with the independent modular computation.

## Replay

Compile the snippet as C++20 (for example with `c++ -O3 -march=native -std=c++20 replay.cpp -o replay`). Run `./replay 6561` for the exceptional masks, or append four masks as arguments. The printed counts are counts with only the prefix-orbit divisibility bound applied, so at the six-zero line they need not be the total number of six-zero inputs. For the rotation-only replay change the choices of `refl` and `neg` to the singletons `{1}` and `{0}`.

```cpp
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using U=uint64_t;
constexpr int M=9,Q=1<<(2*M),N=4*M;
constexpr U ALL=(U(1)<<N)-1;
const int W[4][4]={{1,2,3,4},{-2,1,-4,3},{-3,4,1,-2},{-4,-3,2,1}};
struct Row { U one=0,two=0; std::array<int8_t,N> exact{}; };
int mod(int z,int p){z%=p;return z<0?z+p:z;}
int main(int argc,char**argv){
 int modulus= argc>1?atoi(argv[1]):729;
 std::array<int,4> masks{1,2,4,8};
 if(argc==6)for(int i=0;i<4;i++)masks[i]=atoi(argv[i+2]);
 std::array<std::array<int,N>,N> H{};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int z=W[i/M][j/M],d=mod(j%M-i%M,M); d=std::min(d,M-d);
  int a=d==0||((masks[abs(z)-1]>>(d-1))&1)?1:-1;
  H[i][j]=(z<0?-1:1)*a;
 }
 for(int i=0;i<N;i++)for(int k=0;k<N;k++){
  int h=0;for(int j=0;j<N;j++)h+=H[j][i]*H[j][k];
  if(h!=(i==k?N:0))return 2;
 }
 std::vector<Row> part[2];part[0].resize(Q);part[1].resize(Q);
 for(int h=0;h<2;h++)for(int x=0;x<Q;x++)for(int i=0;i<N;i++){
  int s=0;for(int j=0;j<2*M;j++)s+=((x>>j)&1?-1:1)*H[i][2*M*h+j];
  part[h][x].exact[i]=s;
  int d=mod(s,3); if(d==1)part[h][x].one|=U(1)<<i;if(d==2)part[h][x].two|=U(1)<<i;
 }
 int top=0;for(int v=modulus;v>1&&v%3==0;v/=3)++top;
 int check=1;for(int i=0;i<top;i++)check*=3;
 if(check!=modulus||modulus>200000)return 3;
 std::vector<int> orbit(Q);
 for(int x=0;x<Q;x++)if(!orbit[x]){
  int cnt=0;
  for(int shift=0;shift<M;shift++)for(int refl:{1,-1})for(int neg:{0,1}){
   int y=0;for(int i=0;i<2*M;i++){
    int j=M*(i/M)+mod(refl*(i%M)+shift,M);
    y|=(((x>>i)&1)^neg)<<j;
   }
   if(!orbit[y]){orbit[y]=-1;++cnt;}
  }
  orbit[x]=cnt;
 }
 long long count[37]{},sum[37]{},prefix=0;
 for(int a=0;a<Q;a++)if(orbit[a]>0){
  int w=orbit[a];prefix+=w;const auto &A=part[0][a];
  int av=0;for(int t=w;t%3==0;t/=3)++av;
  for(int b=0;b<Q;b++){
   const auto &B=part[1][b];
   U zero=(ALL^(A.one|A.two|B.one|B.two)) | (A.one&B.two) |(A.two&B.one);
   int z=std::popcount(zero);
   if(z%3)return 4;
   if(z+av>=top)continue;
   count[z]+=w;
   int val=std::popcount((unsigned)(a^b))&1?-w:w;
   for(int i=0;i<N;i++)val=(val*(A.exact[i]+B.exact[i]))%modulus;
   sum[z]+=val;
  }
 }
 if(prefix!=Q)return 5;
 int ans=0,inv2=(modulus+1)/2;
 for(int z=0;z<top;z++)if(z%3==0){
  int s=mod(sum[z]%modulus,modulus);
  for(int i=0;i<N;i++)s=(int)((long long)s*inv2%modulus);
  std::cout<<"zeros "<<z<<" count "<<count[z]<<" contribution "<<s<<"\n";
  ans=(ans+s)%modulus;
 }
 std::cout<<"per mod "<<modulus<<" = "<<ans<<"\n";
}
```

To reproduce the integer cross-check, replace the block beginning at `long long count` through the end with this block. Run it on the default masks:

```cpp
 __int128 total=0;
 for(int a=0;a<Q;a++)if(orbit[a]>0){
  const auto &A=part[0][a];
  __int128 subtotal=0;
  for(int b=0;b<Q;b++){
   const auto &B=part[1][b];
   long long p0=1,p1=1,p2=1,p3=1;
   // Each partial sum is even. The factor 2^36 in Glynn cancels.
   for(int i=0;i<N;i+=4){
    p0*=(A.exact[i]+B.exact[i])/2;
    p1*=(A.exact[i+1]+B.exact[i+1])/2;
    p2*=(A.exact[i+2]+B.exact[i+2])/2;
    p3*=(A.exact[i+3]+B.exact[i+3])/2;
   }
   long long v=p0*p1*p2*p3;
   subtotal+=(std::popcount((unsigned)(a^b))&1)?-v:v;
  }
  total+=orbit[a]*subtotal;
 }
 long long rem=total%6561;
 std::cout<<"per mod 6561 = "<<mod(rem,6561)<<"\n";
 std::string digits;
 if(total<0){std::cout<<"-";total=-total;}
 do {digits.push_back('0'+total%10);total/=10;}while(total);
 for(auto i=digits.rbegin();i!=digits.rend();++i)std::cout<<*i;
 std::cout<<"\n";
}
```
