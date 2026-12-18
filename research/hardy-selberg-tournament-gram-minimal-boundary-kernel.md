# Which prime columns would have to vanish at the exact cyclic Gram boundary?

This is the finite answer to the [shared-kernel warning](https://github.com/eliottcassidy2000/math/blob/fa2f3fe34a737a5f801497ae0cce7ea618ed1d2a/research/selberg-prime-gram-shrinking-spectral-floor.md) applied to the [multiple-register Gram threshold](https://github.com/eliottcassidy2000/math/blob/a52258489483637dd67edd1ee45ce29c7b7de699/research/hardy-selberg-multiple-tournament-gram-trace-norm.md). It does not show that nonlinear arithmetic interpolation preserves these subspaces.

Let A and S be nonzero real skew matrices, of orders q and m, with diag(sqrt(−A²)) constant. Set s=||S||, t=q/||A||_*, and ε*=t/s. Over the complexification put U_± and U_0 for the positive, negative, and zero spectral subspaces of iA. Put V_± for the eigenvalues ±s of iS, each of dimension r. Then **every** feasible Gram at contrast ε* has kernel containing

    ((U_+ ⊕ U_0) ⊗ V_+) ⊕ ((U_- ⊕ U_0) ⊗ V_-).

There exists a feasible Gram whose kernel is exactly this one. The minimal nullity is therefore r(q+dim U_0). For a directed triangle of registers and a five-vertex tournament with a simple top skew singular pair, exactly four out of the 15 complex dimensions are forced null; this is also real nullity four. In a prime outer-product realization every prime vector must annihilate the resulting real subspace separately.

## Necessity

Fix any complex unit w∈V_+. Its compression has form B−t iA where B is real symmetric with diagonal ones, and B≽±t iA. The trace argument at equality gives diagonal entries of B equal to t|a_i| in an eigenbasis of iA, with signed eigenvalues a_i. For a_i≥0 the matrix B−t iA has zero quadratic form on that eigenvector, so by positivity it vanishes there. Thus on each such tensor product vector the full positive Gram has zero quadratic form and vanishes. V_- reverses the sign, and linearity gives the entire stated subspace.

## Sharp construction

Put H=sqrt(−A²), K=sqrt(−S²), and set

    G* = (H/||A||_*·q) ⊗ (K/s) + I ⊗ (I−K/s) + ε* A⊗S.

The diagonal blocks are identity, and the first two terms have symmetric blocks, leaving the prescribed skew signal. If a,b are signed eigenvalues of iA,iS, respectively, the eigenvalue of G* is

    ε* ( |a||b| − a b ) + 1 − |b|/s.

It is positive for |b|<s. For |b|=s it vanishes precisely at the indicated zero or matching signs. This proves sharpness without assuming any particular fibration of the arithmetic repair coefficients.

## Exact floor away from the boundary

At any 0≤ε≤ε*, the largest simultaneously possible least eigenvalue is exactly 1−ε/ε*. Mixing G* with the identity attains it. Conversely if G≽δI then (G−δI)/(1−δ) is again feasible with unit diagonal blocks and contrast ε/(1−δ), so the boundary ceiling forces δ≤1−ε/ε*. In particular a spectral floor of order j^(−γ) consumes exactly the same order of relative contrast margin. It does not choose a separate smaller margin on each graph edge.

```javascript
// Spectral check at the directed triangle boundary, and after adding a margin.
// Use a real skew signal with frequencies +s,-s,+s0,-s0,0.
const a=[0,Math.sqrt(3),-Math.sqrt(3)],s=[2,-2,1,-1,0]
const ce=3/(a.reduce((q,x)=>q+Math.abs(x),0)*2)
const eig=a.flatMap(x=>s.map(y=>ce*Math.abs(y)*Math.abs(x)+1-ce*Math.abs(y)*a.reduce((q,z)=>q+Math.abs(z),0)/3-ce*x*y))
if(eig.some(x=>x< -1e-12)||eig.filter(x=>Math.abs(x)<1e-12).length!==4)throw Error(eig)
const tau=1/17;
const floor=Math.min(...eig.map(x=>tau+(1-tau)*x))
if(Math.abs(floor-tau)>1e-12)throw Error(floor)
return {boundaryNullity:4, floor}
```
