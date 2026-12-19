# Several pendant paths can move all reset overhead off a costly core

This extends [Littlewood's one-path bicyclic counterexample](https://github.com/eliottcassidy2000/math/blob/60c0a30953657040f2f624b40297b188d6816c17/research/littlewood-phase-reset-pendant-path-beats-orientation.md) to arbitrary excess. Use the **vertex-label** model: the modulus of edge uv is the product r_u r_v of its distinct prime endpoint labels. This is different from labeling the edges and testing vertex products.

Let the connected core have d=|E|−|V|≥1. Choose d distinct new cheap primes p_i, put D=Σ_i(p_i−1), and require that every core label exceed D+1. Attach d two-edge paths R_i—p_i—Q_i (the attachment core vertices R_i may repeat), taking the distinct leaf primes Q_i successively large enough. Then:

* the exact correction to the root-count span is **D**, and the only optimal multiplier up to positive scale is ∏_i[p_i];
* any correction built by assigning each edge modulus to one endpoint has extra degree at least **d(min core label−1)**.

Thus for fixed d and fixed cheap labels the orientation overpayment is unbounded, even though the true excess remains fixed. The label gcd of all moduli is one in these examples.

## Restore one order of positivity at a time

Write C₀ for the root polynomial of the core. Its standard q-integer expression is ∏_[uv] [r_u r_v] divided by ∏_v [r_v]^(deg(v)−1). Orient a spanning unicycle so each vertex has one outgoing edge (in-tree arrows point toward the cycle), and orient the d extra edges arbitrarily. Assign each edge to its head. This realizes a nonnegative multiple C₀·∏_[j=1..d][a_j], possibly with repeated core labels a_j. Hence the formal d-fold cumulative series

    C₀/(1−z)^d = (C₀∏_j[a_j]) / ∏_j(1−z^(a_j))

is coefficientwise nonnegative.

Attaching the paths multiplies the core polynomial by ∏_i [p_i]_(z^(R_i)) [Q_i]_(z^(p_i)). Set A=C₀∏_i[p_i]_(z^(R_i)); it is reciprocal with A(1)>0 and its d-fold cumulative coefficients remain nonnegative. Multiplying by all proposed cheap corrections leaves precisely A∏_i[p_iQ_i]. The following smoothing step can be iterated d times:

> If A is reciprocal, A(1)>0 and S(n)=[z^n]A/(1−z)^j is nonnegative, then for every sufficiently large length M, the polynomial A[M] has a nonnegative (j−1)-fold cumulative series.

Indeed the new coefficients are S(n)−S(n−M), with negative indices read as zero. For j≥2, S eventually equals a polynomial of degree j−1 with positive leading coefficient A(1)/(j−1)!, hence is eventually increasing to infinity. Choose M past that tail's start and such that the whole tail beyond M dominates the finitely many earlier values. For j=1, S is eventually A(1), and never exceeds A(1) because the missing partial sum is the reflected initial partial sum of the reciprocal A and is nonnegative. Taking M beyond deg A works. Reciprocity and the positive total survive every box multiplication. Thus one can choose each M=p_iQ_i in succession, using a fresh sufficiently large prime Q_i. After d steps the ordinary coefficients themselves are nonnegative.

## Sharp lower bound and why orientations cannot match it

Near zero the attached root polynomial equals 1/∏[p_i] through degree D+1: the core contributes (1−z)^d up to that prefix; the factors with steps R_i are silent there, and [Q_i]_(z^(p_i)) equals 1/(1−z^(p_i)) through the same prefix. Thus if P=CQ is a nonnegative multiple with P₀>0, its correction satisfies Q≡P∏[p_i] through degree D+1. The coefficient at D is positive. If Q has degree D, the zero coefficient at D+1 forces P₁ through P_(D+1) to vanish because the geometric product has strictly positive coefficients at every degree 0…D. This gives the unique optimum. Initial powers of z can be trimmed before the argument.

An orientation has cost Σ_v(max(outdegree(v)−1,0))(r_v−1). Restrict it to the core: the sum of max(outdegree_core−1,0) there is at least |E|−|V|=d. Pendant edges cannot reduce a core outdegree, so this forces the stated core-label expenditure regardless of the lengths chosen for smoothing.

## Exact two-path check

Take a K₄ core with vertex labels 11,13,17,19. Attach paths 11—2—1009 and 11—3—2003. The root-count span is **9268**, the optimum is **9271**, and the orientation optimum is **9288**. The latter lower bound is attained by directing all three incident core edges out of 11, directing the other triangle cyclically, and both pendant paths toward the core. Below is a direct coefficient check of the nonnegative shortest multiple. This concerns phase profiles in the marked tower, not arbitrary automorphism towers.

```js
const G=n=>Array(n).fill(1n);
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function div(a,b){a=a.slice();const q=Array(a.length-b.length+1).fill(0n);for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}if(a.some(Boolean))throw Error('division');return q;}
function box(a,l){const b=Array(a.length+l-1);let z=0n;for(let i=0;i<b.length;i++){z+=(a[i]??0n)-(a[i-l]??0n);b[i]=z;}return b;}
const v=[11,13,17,19],e=[];for(let i=0;i<4;i++)for(let j=0;j<i;j++)e.push(v[i]*v[j]);
const C0=div(e.map(G).reduce(mul),v.map(p=>mul(G(p),G(p))).reduce(mul));
const A=mul(mul(C0,Array.from({length:12},(_,i)=>i%11===0?1n:0n)),Array.from({length:23},(_,i)=>i%11===0?1n:0n));
const B=box(box(A,2018),6009);
if(B.some(x=>x<0n)||B.slice(1,5).some(Boolean))throw Error('positive witness');
console.log({coreDegree:C0.length-1,rootSpan:B.length-3,exactSpan:B.length,orientationSpan:B.length-3+20});
```
