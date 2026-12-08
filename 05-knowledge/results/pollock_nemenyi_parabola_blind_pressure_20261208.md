# One five-row Pollock trade is invisible to every normalized stress amplitude

The distinct-row trade
    L=(1,5,10,19,25),  R=(0,6,12,16,26)
came from [two reflected-square transfers](orthogonal_prime_moves_pollock_moore_20261208.md). This note links it to the actual [fixed-net stress normal form](five_stress_connection_atlas_20261112/STRESS.md), [parabolic sampling model](five_stress_connection_atlas_20261112/SAMPLING.md), and [six-sheet obstruction](nemenyi_six_sheet_stress_obstruction_20261128/README.md), not just to their shared number five. See also [Neményi's original paper](https://doi.org/10.1002/zamm.19330130506) and [Sáenz's broader theorem](https://link.springer.com/article/10.1007/s00707-008-0118-3). We use only homogeneous isotropic body-force-free local plane elasticity, and prescribe the net but not boundary tractions. Individual point readings are not being identified with their sum.

## 1. Choose the bend where all four summed amplitude sensors agree

Write Delta for sum over R minus sum over L. The row moments of degrees 0 through 4 are
    0,0,0,6,12972.
There is exactly one translation x=t−a making Delta x^4 vanish:
    Delta x^4 = 12972−24a,   a=1081/2.
At this center the site lists on z=x+i x² agree on the four functions 1, x, y and x²+y², since y=x² and x²+y²=x²+x^4. Therefore
    Delta lambda = 0
for **every** allowed real normalized deviator amplitude
    lambda(x,y)=C+b x+d y+A(x²+y²).
Yet Delta x³=6 remains. The lost mode is not caused by having too few switches or choosing a particular stress coefficient: the equal normalized sums hold over the entire four-dimensional amplitude family. The fifth constant is additive pressure p0, and equal sample sizes cancel that constant automatically.

General form: any equal-cardinality signed row trade annihilating x and x² and with nonzero M3 can be made blind on the parabola by choosing a=M4/(4M3). If needed use y=x²+eta, eta>0, to keep all sites strictly in the same regular half-plane. The amplitude identity persists; this general form makes no claim about the angular order or tournaments of arbitrary point lists.

## 2. The pressure mode reads exactly one, and the comparison tournament reads +2

Choose the same regular isothermal net on the upper half-plane for both clouds:
    Z(z)=(2/3) z^(3/2),   h=(Z')²=z.
For A=0 and lambda=C+Bz+conj(B)conj(z), the local stress equations q=h lambda and q_barz=−p_z give
    p=p0−Re(conj(B) z²).
Along the bent parabola the two lists satisfy
    Delta z² = 12i
because Re(z²)=x²−x^4 and Im(z²)=2x³. Thus a y coefficient d produces Delta p=6d and a real x coefficient and C are invisible to that pressure difference. This is spatial pressure variation, not detection of p0.

Use one actual field:
    lambda=(y+1046x+273480)/6,
    p=p0−Re((1046+i)z²/12).
On the parabola, lambda=(x+530)(x+516)/6. It is negative exactly when 10.5<t<24.5, and nonzero at all ten sites. The sample orders have monotone h-argument in a common open half-plane (all x are negative), so the sign of Im(conj(q_i)q_j) is the old locally transitive stress comparison: follow the order on equal signs and reverse it on different signs. The two sign words are
    L: 00010,   R: 00110,     1 means negative.
The two actual five-vertex tournaments have respectively 9 and 11 Hamiltonian paths. At the very same time the normalized amplitude sums agree for every stress in this family and this chosen pressure sum increases by **1**. This is a comparison of two different point clouds on one net, not a single-arc material deformation at fixed sites. If one wants a field with no vanishing amplitude on the entire upper half-plane, lambda=y/6 is positive there and demonstrates the same pressure difference, but the two tournament readings then both become transitive.

This is consistent with the old antipodal and six-sheet obstruction. At fixed sites the determinant comparator sees only signs and switches by a cut. In this test the reader instead changes which five actual sites it samples. The discrepancy is visible to marked data even when all four unmarked linear amplitude sums are equal, much as the older [trace versus divided difference](rational_branch_collision_20261130/PROBES.md) example keeps a direction the trace has lost. Here the extra observation is a cubic pressure moment rather than a divided difference at colliding roots.

## Exact replay (JavaScript)

```js
const L=[1,5,10,19,25], R=[0,6,12,16,26];
const check=v=>{if(!v)throw Error("failed")};
const delta=f=>R.reduce((a,t)=>a+f(t),0)-L.reduce((a,t)=>a+f(t),0);
check([0,1,2,3,4].map(k=>delta(t=>t**k)).join()==="0,0,0,6,12972");
// Use X=2x, so the moment calculations stay integral.
const X=t=>2*t-1081;
check([0,1,2,3,4].map(k=>delta(t=>X(t)**k)).join()==="0,0,0,48,0");
check(delta(t=>4*X(t)**2-X(t)**4)===0); // 16 Re(z²)
check(delta(t=>X(t)**3)===48); // 4 Im(z²)
const neg=t=>(X(t)+1060)*(X(t)+1032)<0;
function count(A){
  const n=A.length,T=Array.from({length:1<<n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)T[1<<i][i]=1;
  for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(T[m][i])
    for(let j=0;j<n;j++)if(!(m&(1<<j))&&((i<j)===(neg(A[i])===neg(A[j]))))
      T[m|(1<<j)][j]+=T[m][i];
  return T[(1<<n)-1].reduce((a,b)=>a+b,0);
}
check(L.map(t=>+neg(t)).join("")==="00010");
check(R.map(t=>+neg(t)).join("")==="00110");
check(count(L)===9&&count(R)===11);
```
