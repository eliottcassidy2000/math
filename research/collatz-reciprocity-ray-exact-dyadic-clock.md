# The 3/4, 10/11, 31/32 reciprocity ray is an exact Collatz address chart

**Proved:** the neighboring-pair family parametrizes a complete dyadic cylinder, with exact precision, and the Collatz drop observable there has an exact finite-read criterion. The parameter cannot be dropped when passing from finite parity tilings to an infinite orbit. This is not a proof of Collatz or an identification of a smooth structure.

## 1. One family and two different uses of 31/32

Write
$
(a_j,b_j)=((7\cdot3^j-1)/2,(7\cdot3^j+1)/2).
$
The first three pairs are (3,4), (10,11), (31,32). The lower entry advances by the *formal* plus branch a↦3a+1, the upper by the formal minus branch b↦3b−1. This is the old common address H↦3H from the [November marked reciprocity chart](https://github.com/eliottcassidy2000/math/blob/492b2e09a45c901abaa9751b8501180fb14b679b/05-knowledge/results/f1_reciprocity_petersen_paley_20261130/README.md). These arrows are not all legal Collatz edges: a1=10 is even. The [31 excluded / (32,32) survives result](https://github.com/eliottcassidy2000/math/blob/82205518aa69a424ec2bd4e549a6bce330ba697d/research/collatz-shared-seed-exact-length-32-two-raw-square-fresh-joins.md) is about marked inverse-path lengths of a different starting seed, not the entries a2,b2.

Keep just the even rungs, a(e)=a_(2e)=(7·9^e−1)/2, b(e)=a(e)+1. For every distinct e,f≥0,
$
v_2(a(e)-a(f))=2+v_2(e-f).
$
Indeed 9−1 has valuation 3, and odd powers preserve that valuation while squaring multiplies by a factor of valuation one at each step. Thus e mod 2^r runs exactly once across all a≡3 mod 4 modulo 2^(r+2). By completion the chart is a scaled isometry from Z₂ onto 3+4Z₂. In the Bernstein–Lagarias parity coordinates it identifies Z₂ with *all* tapes beginning 11, with the first two symbols removed. Explicitly, one backward reading step from terminal y has unique inverse 2y for a zero or (2y−1)/3 for a one over Z₂, and each affine map multiplies distances by 1/2. See [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

Consequently **every length-L tape beginning 11 occurs in exactly one class of ordinary exponents mod 2^(L−2)**. It occurs at arbitrarily large e, even with any prescribed e mod an odd integer, by CRT. A stronger radius or a different smooth atlas which only retains the first L parity bits cannot tell those exponents apart. Nor can a tower of orientation tilings certify that an infinite compatible address has a nonnegative integer exponent: at the limit e can be a genuinely 2-adic number. Unlike a general parity completion, these realizations are restricted to the original one-parameter pair family.

## 2. Exact first odd run and what follows it

Let e_* be the unique 2-adic solution to 7·9^e=−1. A lower seed's initial consecutive-odd run has length
$
r(e)=2+v_2(e-e_*).
$
This follows from the isometry at the special value a(e_*)=−1 and from T_+(x)+1=3(x+1)/2 on odd x. The upper seed runs through exactly r(e) even steps. At time r, if u=(a+1)/2^r, then the upper value is u (odd), the lower value is 3^r u−1 (even). Thus every length r≥2 occurs on its own exact exponent shell, with density 2^(1−r) among e≥0; it is not just an upper bound on an ascent. For e=0 and e=1 the lengths are 2 and 5. At odd rungs j the lower entry is 2 mod 4 and the upper entry is 3 mod 4, so on the minus rail the upper entry has exactly one initial odd step (v₂(b−1)=1). This distinguishes the middle pair without calling the formal arrows genuine orbit edges.

There is no uniform first-drop bound for the lower entries even on any fixed compatible exponent cylinder whose observed word has not yet crossed the coefficient boundary. Append arbitrarily many ones, use the unique exponent class, and use that the affine carry is nonnegative. Nevertheless every such cylinder also contains arbitrarily large e with a finite first drop: append enough zeros to cross, and then take e large enough for the negative coefficient difference to dominate the fixed carry. Both statements quantify over ordinary integer e. Neither supplies a single integer e escaping forever. The all-odd endpoint is e_* and is not a nonnegative integer.


### A genuine common-vertex exclusion on the two initial arms

The lower arm here consists of its initial odd run through the spill 3^r u−1 and all halvings thereafter through the first new odd value. The upper arm stops at its first odd value u. **They intersect only at e=0** (the first common vertex is 4). Before the lower spill its odd values are at least 2^r u−1>u, so cannot equal any even upper value or u. An intersection on the lower halving arm with upper vertex 2^i u would require (3^r−2^j)u=1 for an integer j≥0, obtained by multiplying back through the intervening halvings. Thus u=1 and 3^r−2^j=1. For odd r this forces j=1 by reduction mod 8 and then r=1, outside the chart. For even r, the two powers of two 3^(r/2)−1 and 3^(r/2)+1 differ by 2 and hence are exactly 2 and 4. Therefore r=2, j=3. With u=1 this gives a=3 and e=0. The actual early overlap at e=0 is {4,2,1}. At e=1 the early arms are disjoint even though the two full paths later meet at 8. This is a finite-arm statement at **every** rung of an infinite arithmetic family, not a bound on later joins.

For a direct numerical check on the distinction, u=1 only at e=0,1: 7·9^e+1=2^(r+1) gives an even exponent mod 3 when e≥1. Factoring 2^(r+1)−1 into adjacent odd factors separated by two places 7 in one factor and all of 3^(2e) in the other (or puts everything in one factor and leaves 1, impossible). The only possibility is 7,9. This gives the two all-halving upper starts 4 and 32 but only the first early join.

## 3. The finite-read test for actual first drop

Write 2^t T^t(n)=3^h n+C with C≥0 on a length-t word. If the coefficient first crosses at time s, then no positive start in that cylinder drops earlier. At s a start drops exactly when n>C/(2^s−3^h). All sufficiently large starts in that cylinder therefore drop first at s. In particular the actual first-drop time τ, with infinity allowed and the usual one-point compactification of the discrete positive times, is locally constant at a finite-time integer exactly when τ equals the coefficient stopping time there. If it is larger than the coefficient time, every dyadic neighborhood contains arbitrarily large seeds dropping earlier; the same proof works inside the exponent chart. At a point with infinite actual time the observable is continuous exactly when the coefficient time is infinite: for each finite L all starts sharing its length-L parity word then have τ>L. This is the parity-topological form of the distinction behind Terras's coefficient-stopping-time conjecture; see the [primary work of Rozier and Terracol](https://www.sciencedirect.com/science/article/pii/S0012365X26001913).

For these six literal positive seeds, the coefficient and actual first-drop times agree. In pair order the exact drops are 4/1, 1/5, 56/1, landing at (2,2), (5,10), (23,16). At each one, the stated time is also the *least dyadic precision that can force that time* for all positive seeds in its cylinder. Sufficiency holds since these starts are the least positive representatives modulo 2^s. For necessity, any shorter prefix is still alive and can be extended by all ones through time s. That extension has arbitrarily large positive representatives and cannot drop by s. This is the first crossing of each path against its own height, not the first meeting of the pair and not an inverse-tape bound.

The full-congruence variant of this topological stopping-time test was also obtained in the [parallel split-compactification pass](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md). The distinctive input here is the one-exponent chart and the all-rung initial-arm exclusion.

## 4. Scope and transfer ledger

- [Marked November reciprocity/Petersen chart](https://github.com/eliottcassidy2000/math/blob/492b2e09a45c901abaa9751b8501180fb14b679b/05-knowledge/results/f1_reciprocity_petersen_paley_20261130/README.md): retained the same puncture address across the two sides. Here its affine orbit gives a real 2-adic isometry, not a transport of tournament orientations or Hamilton paths.
- [Horned-sphere tournament commutator towers](https://github.com/eliottcassidy2000/math/blob/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md), with [Alexander's original example](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/): separate stage data from the marked system that glues the stages. Here finite charts give complete local data but do not mark the subset of ordinary exponents. This is a dictionary, not an embedding construction or an identification of the exterior groups. [The concurrent parity-tiling result](https://github.com/eliottcassidy2000/math/blob/e2d8ea2eb1256a356f4d159e9a089765fee72e8b/research/collatz-parity-tilings-cooling-lag-and-smoothing-obstruction.md) proves that a continuous monotone height using only those parity tilings is constant.
- [August Hopf/S6 conductor and clutch audit](https://github.com/eliottcassidy2000/math/blob/d8acb84378af7d0fa725636b6ad2efb2476a7a0a/07-reflections/hopf-s6-triangle-family-conductor-clutch-and-crossfrontier-root-20260824.md): a marked integral-presentation sidecar says what normalization erased. Here the corresponding exact sidecar is the carry C and the original integer n; the slope alone does not determine the first actual drop. No complex integrability or exotic-smoothing premise is used.
- [Concurrent boundary dimension](https://github.com/eliottcassidy2000/math/blob/828f389a9e72d5714ecb0cdd0524606d6ab0e654/research/littlewood-collatz-marked-height-boundary-and-smoothing-obstruction.md): this chart transfers the same dimension H₂(log₃2) to the exceptional exponent set in its own dyadic metric. Restricting to 11 does not change dimension: prepend 11 to map the full live set inside the restriction, with fixed similarity ratio 1/4. This says nothing about whether that set meets ordinary nonnegative exponents. Even exclusion for those exponents would first settle their coefficient stopping times, with the actual carry comparison still to make.

## Replay (Node.js)
```js
const assert = require('node:assert/strict');
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
function check(n){
  let x=n,A=1n,C=0n,D=1n,s=0,t=0;
  for(let j=1;j<=500;j++){
    if(x%2n) { A*=3n; C=3n*C+D; }
    D*=2n; x=T(x);
    assert.equal(D*x,A*n+C);
    if(!s&&A<D) s=j;
    if(!t&&x<n) t=j;
    if(s&&t)return [s,t,x];
  }
  throw Error('finite test exceeded budget');
}
function pow(a,k,m){let b=1n;while(k){if(k%2n)b=b*a%m;a=a*a%m;k/=2n;}return b;}
function val(x){let k=0;while(x%2n===0n){x/=2n;k++;}return k;}
const cases=[[3n,4,2n],[4n,1,2n],[10n,1,5n],[11n,5,10n],[31n,56,23n],[32n,1,16n]];
for(const [n,j,x] of cases) assert.deepEqual(check(n),[j,j,x]);
let r=0n;const roots=[0];let tested=0;
for(let k=1;k<=14;k++){
 const p=1n<<BigInt(k-1), mod=16n*p;
 const f=e=>(7n*pow(9n,e,mod)+1n)%mod;
 const cand=[r,r+p].filter(e=>f(e)===0n); assert.equal(cand.length,1);
 r=cand[0]; roots.push(Number(r));
 for(let e=0n;e<2n*p;e++){assert.equal(f(e)===0n,e===r);tested++;}
}
function word(n,k){let w=0;for(let j=0;j<k;j++){w|=Number(n%2n)<<j;n=T(n);}return w;}
let transitions=0;
for(let k=1;k<=12;k++){
 const L=1<<k, seen=new Set();
 for(let n=1n;n<=BigInt(2*L);n++){
   const w=word(n,k+1),a=w&(L-1),b=w>>>1;
   assert.equal(word(T(n),k),b);
   assert.equal(a>>>1,b&((L>>>1)-1));
   seen.add(w); transitions++;
 }
 assert.equal(seen.size,2*L);
}
let chart=0;
for(let L=2;L<=15;L++){
 const M=1n<<BigInt(L+1),N=1<<(L-2),seen=new Set();
 for(let e=0;e<N;e++){
  const n=(7n*pow(9n,BigInt(e),M)%M-1n)/2n;
  assert.equal(n%4n,3n); const w=word(n,L); assert.equal(w&3,3);
  seen.add(w);chart++;
 }
 assert.equal(seen.size,N);
}
console.log(JSON.stringify({cases:cases.map(([n,j,x])=>[Number(n),j,Number(x)]),roots,tested,transitions,chart}));
```
Expected: six cases above; 32766 phase checks, 16380 de Bruijn transitions, and 16383 exact exponent/tape addresses. These are regression checks, not substitutes for the all-depth proofs.
