# Ternary Paley critical quotients: a rooted cancellation and the order-244 fourth digit

For normalized Paley type I of order 244, the defining-prime residue is **−1 mod 81**. This is one digit beyond the [uniform half-exponent lift](PALEY-MARKED-ORBIT-HALF-LIFT.md). The proof checks ten small but exact critical quotients, and neither asserts an extra uniform digit nor resolves Wang's conjecture.

## Rooting exposes which marked sizes can still cost a digit

Let q=3^e with e odd ≥3, and let U have critical codimension j=(e+1)/2. On W=F_q/U the skew symbol S(a) is the sum of the quadratic character on a+U. The [trace-line formula](ELEMENTARY-ABELIAN-LIFT-PALEY.md) has prefactor ±1 here; reducing each χ₃(t) to t mod 3 gives (S(a)\equiv L(a)\pmod3) for a linear functional L on W. Thus the circulant skew matrix B(a,b)=S(b−a) reduces to L(b)−L(a).

Let C_k be the degree-k coefficient of `per(I+zB)`, and D_k the part in which a chosen row 0 is moved (k>0). Simultaneous translation is transitive on W, so counting each weighted permutation once for each moved row yields

    k C_k = 3^j D_k.

In fact D_k≡0 mod 3 for every k. If L is zero this is immediate. Otherwise each fiber of L has size 3^(j−1), divisible by 3. Use an order-three permutation on W that fixes the zero fiber pointwise and acts by disjoint triples on both other fibers. It preserves the matrix weights mod 3 and preserves the marked condition. A fixed permutation sends 0 to a fixed point, hence into its own L fiber, so its moved-row entry vanishes mod 3. Nonfixed orbits are multiples of 3. Consequently the only nonconstant coefficients not already divisible by 3^(j+1) have k divisible by 6: odd k vanish by transposition/skew symmetry, and k prime to 3 is covered by the rooted identity. This is a structural screen, not a proof that all multiples of six vanish to the target precision.

## Exact critical digit for q=3⁵

Use F₃[t]/(t⁵−t+1), which has no linear or irreducible quadratic factor and is therefore irreducible. Here j=3 and U is two-dimensional. Multiplication by a field scalar preserves each quotient permanent: a nonsquare replaces B by −B, which is transpose. Scale so that 1∈U. There are 40 such planes; their ten scalar classes are represented by U=span{1,a} with a encoded in the base-three polynomial basis by

    3, 9, 12, 15, 27, 42, 45, 51, 84, 123.

Completeness can be checked by sorting the 9 elements of xU for every x∈F_q× and comparing the resulting minimum lists for the 40 input planes. Each scalar orbit contains 121 planes: the scalar stabilizer is F₃×, since stabilizing a proper plane by an element outside F₃ would force it to be a subspace over F₃[x]=F_q (5 is prime). Indeed 121×10=1210, the full Grassmannian size.

Form the 27-row quotient using an additive complement to U, greedily adjoining independent elements from 1,t,t²,t³,t⁴ in that order. For all ten planes, **per(I+B)≡1 mod 243** by exact finite arithmetic. Thus the top (codimension three) fixed strata all equal −1 mod 81. Lower strata already contribute the same constant after their filtered Möbius weights: the marked estimate is at least j+2 at their respective codimensions j≤2, since γ≥1 and k−v₃(k)≥2 for k≥2. This proves the order-244 residue above.

One further digit is reduced to a single 81-row quotient but not evaluated here. At r=5 and modulus 243, codimensions ≤2 still contribute only the constant after weighting, and the codimension-three terms were checked mod 243. All 121 codimension-four subspaces are lines and are equivalent under field scalars. For any one such line L₀, the exact remaining problem is

    per(H_244)+1 ≡ −121·(per(I+B_(L₀))−1) mod 243.

Contrast q=27: its critical quotient for U=F₃·1 has `per(I+B)=72064≡55 mod 81`, by direct 9-row subset DP. It is 1 mod 27, but not 1 mod 81. This warns against extrapolating the extra observed digit at q=243.

## Finite replay

Below are the actual integer quotient symbols in the additive complement order above. Their Gram check certifies ((I+B)^T(I+B)=244I−9J). Compile as C++20 with optimization and run with argument 0 through 9. Besides signed Glynn, an independent Ryser pass was checked by using input coordinates `((a>>j)&1)` instead of signs, removing the sign complement action, and replacing final normalization by `total=((-total)%M+M)%M`, since the dimension is odd. Both methods give 1 in every row.

```cpp
#include <array>
#include <bit>
#include <cstdlib>
#include <iostream>
const int S[10][27]={{0,7,-7,-5,-1,-3,5,3,1,3,1,-1,1,-1,3,-1,3,1,-3,1,-1,1,-1,-3,-1,-3,1},
{0,-5,5,-3,-5,-1,3,1,5,5,-3,1,-1,3,1,-1,3,1,-5,-1,3,1,-1,-3,1,-1,-3},
{0,-3,3,-5,1,-5,5,5,-1,-1,-1,5,3,-3,3,1,1,1,1,-5,1,-1,-1,-1,-3,-3,3},
{0,-1,1,-5,-3,-1,5,1,3,-1,1,3,-3,5,1,1,-3,5,1,-3,-1,-1,-5,3,3,-1,-5},
{0,-3,3,1,1,7,-1,-7,-1,-1,-1,5,3,3,-3,1,1,1,1,-5,1,-1,-1,-1,-3,3,-3},
{0,-3,3,3,3,3,-3,-3,-3,-1,-1,5,5,-1,-1,5,-1,-1,1,-5,1,-5,1,1,-5,1,1},
{0,-5,5,1,-1,3,-1,-3,1,-1,3,7,3,1,-1,1,-1,-3,1,-7,-3,-1,3,1,-3,1,-1},
{0,1,-1,1,-1,3,-1,-3,1,7,-1,3,5,-3,1,-3,1,-1,-7,-3,1,3,1,-1,-5,-1,3},
{0,-1,1,3,-1,7,-3,-7,1,-1,1,-3,-1,-5,3,-1,1,-3,1,3,-1,1,3,-1,1,-3,5},
{0,-3,3,5,-1,5,-5,-5,1,-1,-1,-1,-5,1,1,3,-3,-3,1,1,1,-3,3,3,5,-1,-1}};
int add(int a,int b){int u=0,p=1;for(int i=0;i<3;i++,a/=3,b/=3,p*=3)u+=p*((a+b)%3);return u;}
int neg(int a){return add(a,a);}
int main(int argc,char **argv){
 constexpr int B=512,M=243;
 const int id=argc>1?atoi(argv[1]):0;
 int H[27][27];for(int i=0;i<27;i++)for(int j=0;j<27;j++)H[i][j]=(i==j)+S[id][add(j,neg(i))];
 for(int i=0;i<27;i++)for(int j=0;j<27;j++){
  int z=0;for(int k=0;k<27;k++)z+=H[k][i]*H[k][j];
  if(z!=(i==j?244:0)-9)return 2;
 }
 std::array<std::array<std::array<int,27>,B>,3> C;
 for(int k=0;k<3;k++)for(int a=0;a<B;a++)for(int i=0;i<27;i++){
   int s=0;for(int j=0;j<9;j++)s+=((a>>j)&1?-1:1)*H[i][k*9+j];C[k][a][i]=s;
 }
 std::array<int,B> orbit{};for(int a=0;a<B;a++)if(!orbit[a]){
  int w=0;for(int g=0;g<9;g++)for(int sign=0;sign<=(argc>2?0:1);sign++){
   int b=0;for(int k=0;k<9;k++)b|=(((a>>k)&1)^sign)<<add(g,k);
   if(!orbit[b]){orbit[b]=-1;w++;}
  }
  orbit[a]=w;
 }
 int cover=0;long long total=0;
 for(int a=0;a<B;a++)if(orbit[a]>0){
   cover+=orbit[a];
   for(int b=0;b<B;b++)for(int c=0;c<B;c++){
    long long v[3]={1,1,1};
    for(int i=0;i<27;i++)v[i/9]*=C[0][a][i]+C[1][b][i]+C[2][c][i];
    long long w=(v[0]%M)*(v[1]%M)*(v[2]%M)%M;
    total+=(std::popcount(unsigned(a^b^c))&1?-w:w)*orbit[a];
   }
 }
 if(cover!=B)return 3;
 total=(total%M+M)%M;for(int i=0;i<27;i++)total=total*122%M;
 std::cout<<id<<" "<<total%81<<" "<<total<<"\n";
}
```

The reduction retains the precise dependence at the next layer, rather than treating the first successful compression as complete. The seminar's [depth-one versus higher-depth obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894610234849) motivated separating the tested digit from its immediate successor.
