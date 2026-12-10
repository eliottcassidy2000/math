# Paley I: a half-exponent lift from the marked cross-block orbits

This improves the [elementary-abelian Paley congruence](ELEMENTARY-ABELIAN-LIFT-PALEY.md) from about e/3 to (e+1)/2 digits. Let H be normalized Paley type I of order p^e+1 (so p^e≡3 mod 4 and e is odd), and let A be any n-by-n sign matrix. For every integer 1≤r≤(e+1)/2,

    per(A⊗H) ≡ (−1)^n per(A)^(p^(r−1)+1)  mod p^r.

In particular per(H)≡−1 mod p^((e+1)/2). This does not cover arbitrary Hadamards.

## Mark the entrances, not just the block weights

Use the previous filtered subgroup inversion, with c_j the coefficient on codimension-j subgroups. Its divisibility is at least p^((r−j)(r−j−1)/2). For such a subgroup U, the U-fixed weighted sum factors into the fixed singleton type and the finite quotient. In the latter, regroup the indices by cosets in W=F_p^e/U. There are p^j blocks, each of size n, diagonal block −A, and off-diagonal entries divisible by p^γ with γ=(e+1)/2−j≥1. This is the trace–Gauss-sum divisibility from the preceding result.

The group W acts freely by simultaneous translation on the finite quotient rows and columns, preserving the weights and the number k of cross-block entrances of a permutation. If one permutation has stabilizer T≤W, its set of k cross-block **rows** is T-invariant. The translation action is free even with the extra n indices, so |T| divides k. For k>0 its orbit therefore contributes a multiple of

    p^(γ k + max(0,j−v_p(k))).

There is no permutation with k=1: block row and column balances would fail. For k≥2, γ k−v_p(k)≥1, so the displayed exponent is at least j+1. This proves the U-fixed sum is (−1)^n per(A)^(p^j+1) modulo p^(j+1), without relying only on the two entrance factors.

Now j+1+(r−j)(r−j−1)/2≥r, so weighting the U-fixed sums by c_j kills all those errors mod p^r. For any integer a, a^(p^j)≡a^(p^(r−1)) mod p^(j+1), by iterating Fermat for units or direct divisibility for nonunits. This replacement uses the same inequality, and the c_j sum over all U is 1. The claimed formula follows.

## What happens just beyond the uniform proof

At critical codimension j=(e+1)/2 the earlier Gauss-sum valuation γ drops to zero. One term still cancels without the generic estimate: for A=[1], writing S for the skew quotient off-diagonal symbol with m=p^j rows, the degree-two correction to per(I+S) is −m·Σ_a S(a)²/2. Parseval with additive characters gives Σ_a S(a)²=(m−1)p^(e−j) because all nonzero quotient frequencies have squared Fourier magnitude p^e. Thus the quadratic correction has valuation e, even at critical codimension. This leaves higher marked terms, not quadratic ones, as the obstacle to another general digit.

For p=3,e=3, the uniform theorem gives two digits, but the exact normalized Paley order-28 permanent is **668622959673344**: it is −1 mod 27 and **53 mod 81**. Independently the 13 line quotients and the 13 hyperplane quotients all give −1 mod 27, checked by subset DP over their 9- or 3-row finite blocks; the filtered coefficients at r=3 are 27, −3, 1. It is therefore not valid to extrapolate an indefinite −1 sequence from those quotient residues.

## Replay of the exact order-28 value

Use the field F₃[t]/(t³−t−1), whose defining cubic has no root. Fix the infinity sign to +1; global sign reversal then contributes a factor 2 to the sum of products of (Hx)_i/2. With a fixed sign vector these coordinates have squared norm 196. Any partial product is bounded by (196/k)^(k/2)≤7^14 for k≤28, so the products fit signed 64 bits and the full sum fits signed 128 bits. The code checks the exact Hadamard Gram matrix. It was run both with prefix-orbit multiplicities and with every prefix retained, and got the same exact integer.

```cpp
#include <array>
#include <bit>
#include <iostream>
#include <string>
#include <algorithm>
constexpr int N=28, M=9, masks=512;
using A=std::array<int,N>;
using I=__int128_t;
int add(int a,int b){int w=0,t=1;for(int i=0;i<3;i++,t*=3,a/=3,b/=3)w+=t*((a+b)%3);return w;}
int neg(int a){return add(a,a);}
int mul(int a,int b){
 int f[3]={a%3,a/3%3,a/9},g[3]={b%3,b/3%3,b/9},h[5]{};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)h[i+j]+=f[i]*g[j];
 for(int k=4;k>=3;k--){h[k-2]+=h[k];h[k-3]+=h[k];}
 return h[0]%3+3*(h[1]%3)+9*(h[2]%3);
}
int chi(int a){if(!a)return 0;int b=1;for(int i=0;i<13;i++)b=mul(b,a);return b==1?1:-1;}
void print(I v){std::string d;if(v<0){std::cout<<"-";v=-v;}
 do {d.push_back('0'+v%10);v/=10;}while(v);std::reverse(d.begin(),d.end());std::cout<<d<<"\n";}
int main(int argc,char**){
 std::array<A,N> H;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)H[i][j]=(i==27||j==27)?1:-(i==j)-chi(add(j,neg(i)));
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int s=0;for(int k=0;k<N;k++)s+=H[i][k]*H[j][k];
  if(s!=(i==j?N:0))return 2;
 }
 std::array<std::array<A,masks>,3> C;
 for(int a=0;a<masks;a++)for(int b=0;b<3;b++)for(int j=0;j<N;j++){
  int s=0;for(int k=0;k<M;k++)s+=((a>>k)&1?-1:1)*H[j][b*M+k];
  C[b][a][j]=s;
 }
 std::array<int,masks> orbit{};
 if(argc>1)orbit.fill(1);else for(int a=0;a<masks;a++)if(!orbit[a]){
   int count=0;
   for(int g=0;g<M;g++){
    int b=0;for(int k=0;k<M;k++)b|=((a>>k)&1)<<add(k,g);
    if(!orbit[b]){orbit[b]=-1;count++;}
   }
   orbit[a]=count;
 }
 I total=0;int cover=0;
 for(int a=0;a<masks;a++)if(orbit[a]>0){
  cover+=orbit[a];
  for(int b=0;b<masks;b++)for(int c=0;c<masks;c++){
   long long x[4]={1,1,1,1};
   for(int j=0;j<N;j++)x[j%4]*=(1+C[0][a][j]+C[1][b][j]+C[2][c][j])/2;
   const long long s=x[0]*x[1]*x[2]*x[3];
   total+= ((std::popcount(unsigned(a^b^c))&1)?-I(s):I(s))*orbit[a];
  }
 }
 if(cover!=masks)return 3;
 total*=2;
 print(total);
 for(int p:{27,81,243,729})std::cout<<p<<": "<<(long long)((total%p+p)%p)<<"\n";
}
```

The new idea is an exact separation of the marked cross-block strata, analogous in spirit to the [seminar's threshold-dependent finite continuation](https://app.slack.com/archives/C0CR5PHT4LR/p1796894492260979), but here the cutoff is controlled by stabilizer order rather than a probabilistic tail.
