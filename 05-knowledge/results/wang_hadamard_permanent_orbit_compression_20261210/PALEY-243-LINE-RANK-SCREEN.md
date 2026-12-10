# The order-244 fifth digit reduces to seven rooted coefficients

The [order-244 quotient reduction](PALEY-TERNARY-CRITICAL-QUOTIENT.md) left one 81-row permanent modulo 243. The [marked perturbation theorem](PALEY-TERNARY-UNIFORM-EXTRA-DIGIT.md) shows it depends only on its mod-3 symbol. Here an integral factorial bound and exact small-degree cancellations reduce that permanent to seven rooted coefficients. This does not evaluate the fifth digit.

## Rank ten, with a factorial penalty in higher degrees

Let B be the skew circulant on W=F₂₄₃/F₃ with S(x)=Σ_(t∈F₃) χ(x+t). Modulo 3, the quadratic character is the field power x^121, and 121=1+3+9+27+81. Therefore

    S(x) = Σ_(t∈F₃) ∏_(i=0)^4 (x^(3^i)+t) mod 3.

Summing over t kills t⁰, t¹, t³, t⁵ and leaves only t² and t⁴. The coefficient functions x↦x^(3^i) are F₃-linear, so the symbol is cubic plus linear in quotient coordinates. In B(a,b)=S(b−a), every monomial has degree at most one in a or at most one in b. Grouping by the constant and the four coordinate functions on either side gives rank at most ten over F₃. Direct row reduction gives exactly ten (but equality is not needed for the screen).

More generally, if an integer matrix has mod-3 rank ≤R, any k-row square submatrix permanent is divisible by

    3^max(0, ceil((k−2R)/3)).

Lift any length-R factorization modulo 3 to integer factors and write the matrix as XY+3E. In the permanent expansion, choose t rows from 3E and allocate the other k−t rows to R rank-one factors. With a_i rows allocated to factor i, permuting the columns assigned to that factor gives a_i!, while t rows supply 3^t. Therefore the exponent is at least t+Σ floor(a_i/3) ≥ ceil((k−2R)/3). The factors need not respect translation; the bound holds for individual submatrices.

Let C_k be the coefficient of z^k in per(I+zB) and D_k the sum of the k-row principal permanents of B that contain row 0. Then kC_k=81D_k by translation. Odd degrees vanish by transposition. The rank penalty kills every even k≥22 modulo 243, since ceil((k−20)/3)≥1+v₃(k) there.

## Three small degrees vanish

Use the integer quotient symbol for the trace identities. Here B²=−243I+3J, by the nonzero additive Fourier eigenvalues of the skew Paley symbol (or the exact Gram check below). Thus the sum R_i of the squares in row i is 240, and if T=Σ_(i<j)b_ij² then T=81·120. In particular C₂=−T≡0 mod 243. If E₄=Σ_(i<j)b_ij⁴, decomposition of four moved vertices into two edges or a 4-cycle gives

    C₄ = T²/2 − Σ_i R_i² + E₄ + tr(B⁴)/4.

Indeed the disjoint pairs contribute T²/2−ΣR_i²/2+E₄/2, while stripping the backtracks from tr(B⁴)/4 gives the cycle term. The first, second and fourth terms vanish modulo 243 using the Gram identity. For E₄ use E₄=(81/2)Σ_a S(a)^4 and S(a)^4≡S(a)^2 mod 3, with Σ S²=240. This proves C₄≡0 too.

The degree-six rooted sum was evaluated two ways: the even cycle cover expansion, and an independent subset DP on each six-row principal submatrix. Both give D₆=−9045079920 for the exact symbol and −176555160 for its balanced mod-3 lift. Both are 0 mod 9, which gives C₆≡0 mod 243.

Thus only k=8,10,12,14,16,18,20 remain. In k=3^s u with 3∤u, recover C_k modulo 243 as 3^(4−s)·u^(-1)D_k. These seven D_k are needed at respective moduli 3,3,9,3,3,27,3. They are not evaluated here; in particular rank alone does not certify the remaining digit.

## Checks on possible symmetry compression

In the t,t²,t³,t⁴ coordinate basis of F₃[t]/(t⁵−t+1) modulo the line of constants, the mod-3 symbol is

    000010002022221102011210121120022122211110210221201112201211011121212120122102202

where each index is a base-three vector starting at the coefficient of t. No nonzero translation is a period: compare the digit array with each of the 80 nonzero additive shifts. Its linear isometry group consists of the five Frobenius maps, checked by enumerating independent basis images and rejecting a partial map whenever it changes any value on its current subspace. The numbers of surviving partial images at depths 1,2,3,4 are 20,30,10,5. This rules out a collapse by simply forgetting a linear coordinate, or gaining a new affine Sylow 3-action from the symbol's linear isometries. It is not a claim about arbitrary non-affine symmetries.

The [seminar's necessary Sylow packet criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796895029905769) suggested testing actual 3-symmetries rather than extrapolating them from rank. The [low-order-overlap budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796895046063229) similarly suggested screening degrees by their individual precision.

## Replay of the degree-six certificates

Compile as C++20 and use no argument for the even-cycle sum, or any argument for subset DP. Both print `120 -9045079920 -176555160 mod9 0 0`.

```cpp
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
int d[243][5], B[81][81], C[81][81]; int mod3(int x){return (x%3+3)%3;}

int add(int a,int b){int r=0;for(int i=4;i>=0;i--)r=3*r+(d[a][i]+d[b][i])%3;return r;}
int mul(int a,int b){int h[9]{};for(int i=0;i<5;i++)for(int j=0;j<5;j++)h[i+j]+=d[a][i]*d[b][j];for(int k=8;k>=5;k--){h[k-4]+=h[k];h[k-5]-=h[k];}int r=0;for(int i=4;i>=0;i--)r=3*r+mod3(h[i]);return r;}
int chi(int a){int v=1;for(int p=121;p;p/=2,a=mul(a,a))if(p%2)v=mul(v,a);return v==2?-1:v;}
int main(int argc,char**){
 for(int a=0;a<243;a++)for(int i=0,k=a;i<5;i++,k/=3)d[a][i]=k%3;
 int S[81];for(int a=0;a<81;a++)S[a]=chi(3*a)+chi(3*a+1)+chi(3*a+2);
 for(int a=0;a<81;a++)for(int b=0;b<81;b++){int x=add(add(3*a,3*a),3*b)/3;B[a][b]=S[x];C[a][b]=(S[x]+6)%3;}
 for(int a=0;a<81;a++)for(int b=0;b<81;b++){int z=0;for(int k=0;k<81;k++)z+=B[a][k]*B[b][k];if(z!=(a==b?243:0)-3)return 1;}
 vector<array<int,7>> perms;array<int,6> p{0,1,2,3,4,5};
 do{bool vis[6]{},ok=true;int ways=1;for(int i=0;i<6;i++)if(!vis[i]){int n=0,j=i;do{n++;vis[j]=true;j=p[j];}while(j!=i);if(n%2||(n>2&&p[i]>find(p.begin(),p.end(),i)-p.begin())){ok=false;break;}if(n>2)ways*=2;}
 if(ok)perms.push_back({p[0],p[1],p[2],p[3],p[4],p[5],ways});
 }while(next_permutation(p.begin(),p.end()));
 long long sums[2]{};for(int mode=0;mode<2;mode++){
 auto &A=mode?C:B;
 if(mode)for(auto &r:A)for(auto &x:r)if(x==2)x=-1;
 for(int a=1;a<77;a++)for(int b=a+1;b<78;b++)for(int c=b+1;c<79;c++)for(int d=c+1;d<80;d++)for(int e=d+1;e<81;e++){
 int v[6]{0,a,b,c,d,e};int w[6][6];for(int i=0;i<6;i++)for(int j=0;j<6;j++)w[i][j]=A[v[i]][v[j]];
 if(argc==1){for(auto &q:perms)sums[mode]+=q[6]*w[0][q[0]]*w[1][q[1]]*w[2][q[2]]*w[3][q[3]]*w[4][q[4]]*w[5][q[5]];}
 else {int f[64]{1};for(int m=1;m<64;m++){int row=__builtin_popcount(m)-1;for(int b=m;b;b&=b-1){int j=__builtin_ctz(b);f[m]+=w[row][j]*f[m^(1<<j)];}}sums[mode]+=f[63];}
 }
 }
 cout<<perms.size()<<" "<<sums[0]<<" "<<sums[1]<<" mod9 "<<(sums[0]%9+9)%9<<" "<<(sums[1]%9+9)%9<<"\n";
}
```
