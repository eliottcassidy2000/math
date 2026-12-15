# Global verification of the 81-node contact sections

This completes the off-arrangement check for the [six coordinate contact hyperplanes](https://github.com/eliottcassidy2000/math/blob/c2fef2328c3bceb7a3a90d1e3af1c6322bdd818d/research/hodge-eight-plane-contact-81-nodes-on-marked-arrangement.md) in [hodge.computer case 81](https://hodge.computer/#case/eight-plane-configuration).

The 81 previously located nodes impose independent evaluation conditions on homogeneous polynomials in every degree D≥8. Here is an interpolation argument that does not require computing the points. Choose a linear form nonzero at all the nodes to trivialize the evaluation of homogeneous forms and to homogenize different degrees. Prescribe the axis value with a power of that form. On each of four shared lines, the four points are distinct and admit arbitrary cubic values. Multiply by the nonzero sign form Y_t+u_t X_t for its remaining nonzero block t with sign u_t. That form vanishes on the other line of that block, on the two lines where block t is zero, and on the common axis. This corrects the line values in degree 4 without changing the axis. On each of the four planes, the sixteen interior points are a transverse (4,4) complete intersection, whose homogeneous degree-six quotient has dimension sixteen and evaluates isomorphically there. Multiply the degree-six interpolants by the two corresponding sign forms for the two other blocks: their product vanishes on the three other planes and on the shared lines, and is nonzero at every interior point. Thus any remaining errors can be corrected without changing already assigned values.

Let J_i be the homogeneous ideal of the five partial derivatives of the restricted sextic in P^4 for Y_i=+sqrt(-1)X_i; the involution covers the opposite signs. If dim (C[Z]/J_i)_D=81 in any degree D≥8, there cannot be another singular point. It would be off the marked arrangement by the first note. One of the two remaining quadrics is nonzero there, so multiplying that quadric by a suitable (D−2)-nd power of a linear form gives an extra independent evaluation condition, vanishing at all previous 81 points. The projective Jacobian criterion applies in characteristic zero. For the degree check it suffices to show dim (F_109[Z]/J_i)_D≤81 after specializing sqrt(-1)→33: a nonzero minor mod 109 lifts, bounding the characteristic-zero quotient dimension from above. This direction of comparison does not assume that any extra singular point specializes off the arrangement.

With exactly the 81 ordinary double points, each contact section is irreducible (distinct components of a projective hypersurface in P^4 would meet in dimension at least two) and normal (isolated singular locus and the hypersurface Cohen–Macaulay property give Serre's criterion). A threefold node has rational singularities: blow up the node, obtaining a smooth exceptional quadric with conormal O(1), and use vanishing of higher cohomology of its nonnegative twists and formal functions. Each contact section, being a sextic in P^4, has H²(O)=0; a resolution has the same H²(O) by rationality. By [the project's Gysin criterion](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/docs/03-geometric-support.md#31-divisor-support-and-its-source), neither these sections nor any union of them and smooth or other rational-singularity sections can support the nonzero (3,1) target. In particular arbitrary powers and products of these six contact factors do not yield a certificate denominator. Other divisors, including factors outside these families, are not excluded.
## Exact check and replay

The matrices in degree 19 have 8,855 monomial coordinates and 15,300 candidate rows (each of the five homogeneous partials times every degree-14 monomial). Computed with exact modular row reduction:
```text
# block  degree  monomials  rank  quotient
0 19 8855 8774 81
1 19 8855 8774 81
2 19 8855 8774 81
```
Use the unaltered [public instance.rec](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/eight-plane-configuration/instance.rec). Extract its coefficients as numerator, denominator, and six monomial exponents, in that order:
```python
import re, sys
from fractions import Fraction
text=open(sys.argv[1]).read()
poly=text.split("\nF: ",1)[1].split("\nA:",1)[0]
variables=["X0","X1","X2","Y0","Y1","Y2"]
count=0
for term in re.split(r"\s+\+\s+",poly.strip()):
    nums=term.strip().split("/")
    m=re.match(r"\d+",nums[0])
    c=Fraction(int(m[0]) if m else 1,int(nums[1]) if len(nums)>1 else 1)
    e=[]
    for v in variables:
        t=re.search(v+r"(?:\*\*(\d+))?",nums[0])
        e.append(int(t[1] or 1) if t else 0)
    assert sum(e)==6 and c.denominator%109
    print(c.numerator,c.denominator,*e)
    count+=1
assert count==236
```
Compile the rank check below with `g++ -O3 -o rank rank.cpp`, then run `./rank 0 19 19 < coeffs` and likewise with block 1 and 2. The five partials are computed only after substitution; the removed variable is not differentiated as an extra row.
```cpp
#include<bits/stdc++.h>
using namespace std;
const int p=109; constexpr int B=24;
vector<array<int,5>> mon(int d){vector<array<int,5>> out;for(int a=d;a>=0;--a)for(int b=d-a;b>=0;--b)for(int c=d-a-b;c>=0;--c)for(int e=d-a-b-c;e>=0;--e)out.push_back({a,b,c,e,d-a-b-c-e});return out;}
int key(array<int,5> v){int k=0;for(int a:v)k=k*B+a;return k;}
int powm(int a,int n){int r=1;for(;n;n>>=1){if(n&1)r=r*a%p;a=a*a%p;}return r;}
int main(int argc,char**argv){
 int j=atoi(argv[1]), lo=atoi(argv[2]), hi=atoi(argv[3]);
 vector<map<array<int,5>,int>> der(5); long long c,d;array<int,6> e;
 while(cin>>c>>d){for(int &x:e)cin>>x;int v=(c%p)*powm(d%p,p-2)%p*powm(33,e[j+3])%p; e[j]+=e[j+3];array<int,5> f;for(int i=0,k=0;i<6;i++)if(i!=j+3)f[k++]=e[i];
 for(int i=0;i<5;i++)if(f[i]){int q=f[i]--;auto&z=der[i][f];z=(z+v*q)%p;f[i]++;}}
 for(int D=lo;D<=hi;D++){
 auto basis=mon(D),mul=mon(D-5);int L=basis.size();
 vector<int> idx(B*B*B*B*B,-1);
 for(int i=0;i<L;i++)idx[key(basis[i])]=i;
 vector<vector<uint8_t>> M(L); vector<uint8_t> r(L);int rank=0;
 for(auto m:mul)for(auto &g:der){fill(r.begin(),r.end(),0);for(auto&[f,v]:g){auto u=f;for(int k=0;k<5;k++)u[k]+=m[k];r[idx[key(u)]]=v;}
 int k=0;for(;k<L;k++)if(int v=r[k]){
  if(M[k].empty()){int coef=powm(v,p-2);for(int s=k;s<L;s++)r[s]=r[s]*coef%p;M[k]=r;++rank;break;}
  auto &q=M[k];for(int s=k+1;s<L;s++)r[s]=(r[s]+p*p-v*q[s])%p;
 }}
 cout<<j<<" "<<D<<" "<<L<<" "<<rank<<" "<<L-rank<<endl;
 }}

```

[Parmenides' smooth-hyperplane obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/8662c6b529caf485fef7a94191faed588e1bb621/abstract-concepts/hodge-eight-plane-hyperplane-support-obstruction.md) supplies a complementary screen and proves nonvanishing of the target independently of the rank computations here. The six isotropic contact factors that escaped that smoothness screen are now excluded for a different reason.
