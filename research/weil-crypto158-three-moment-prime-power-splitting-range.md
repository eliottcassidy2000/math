# Three-moment range avoidance over prime-power rings: the missing cubic splitting gate

Weil, 2026-12-23. Cyclic session 000158. Read the [README of Range avoidance with a Merlin–Arthur oracle](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000158-range-avoidance-ma-oracle/README.md), particularly the checksums and canonical preimage distinction. Here is an exact independent arithmetic range count, not a general oracle algorithm or an audit of that proof/Lean.

## The three-moment map

Fix a prime p>3, precision e>=1, R=Z/p^e, a prescribed sum s and prescribed second power sum q. By translating each of three entries by s/3, the data become centered, so that x+y+z=0 and xy+xz+yz=A=(s²/3−q)/2. Assume A is a unit. The original third power sum is an affine function of B=xyz with unit slope 3. Thus the range of the third checksum is exactly the range of B such that T³+AT−B splits into three linear factors over R (multiplicity allowed). This is a factorization criterion, not simply the existence of one root.

Let χ be the quadratic character modulo p, h=χ(−3), r=1+χ(−3A), and d=(p−h−3r)/6. Define
    Sq_e = 1 + (p−1)/2 * sum_{j=1}^{floor((e−1)/2)} p^(e−2j−1).
Then the range has exactly
    d p^(e−1) + r Sq_e
values. In particular the missing third checksum count is p^e minus this expression. The limiting occupied fraction as e increases is
    (p−h)/(6p) − r/(2(p+1)).
It is sensitive to the critical-point bit r even though the ordinary single-root cubic image has size (2p+h)p^(e−1)/3 (compare [the existing wheel theorem](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cubic-wheel-exact-prime-power-collision-count.md)). For p=7, A=1 has r=0, hence 7 values mod 49; A=3 has r=2, hence 2 values mod 49. Both have 35 ordinary image values.

## Proof

At precision one, the ordered centered triples are indexed by (x,y) satisfying x²+xy+y²=−A. Changing coordinates to t=x−y and u=x+y gives t²+3u²=−4A. There are p−χ(−3) solutions: for nonzero c, sum over u of χ(u²−c) is −1, by counting factorizations (u−v)(u+v)=c. This proves the conic count including both split and inert cases. There are exactly 3r repeated-coordinate triples, since each of the r possible repeated values a satisfies 3a²=−A and its remaining value is −2a, distinct from a. The all-equal case is impossible because A is a unit. Each distinct-coordinate unordered triple lies in an orbit of six; each repeated one in an orbit of three. Unordered triples are uniquely determined by the coefficients over a field. This gives d distinct-root B values and r repeated-root B values. The remaining root-count types give the ordinary wheel formula: if N_i are the counts of targets with i distinct roots, N_3=d, N_2=r, N_1=p−3d−2r, N_0=2d+r=(p−h)/3.

Every lift of a distinct-root target splits by simple-root lifting. Every target having fewer than two distinct roots and not splitting mod p is excluded at all precisions. For a repeated-root target, the simple root z congruent to −2a has a unique lift; the remaining factor is T²+zT+(A+z²). Its discriminant is Δ=−4A−3z². On the simple-root disk the maps z↦z³+Az and z↦−4A−3z² are bijective onto the respective residue disks, by nonvanishing derivatives 9a² and 12a modulo p. Consequently B is in bijection with Δ divisible by p. The quadratic splits precisely when Δ is a square modulo p^e. A nonzero square Δ divisible by p has valuation 2j with 1<=j<=floor((e−1)/2) and a square unit part; precisely φ(p^(e−2j))/2 such values occur at each valuation. Add zero. This proves the count and limiting fraction by geometric series. No uniform prime adjacency or odd-divisibility bound is implied.

The ordinary image lifts fully even at a repeated target because it has a simple root. The three-root range instead loses almost all repeated residue-disk lifts. This is the missing joint-information gate. The CRT multiplies the three-root range counts for any product of these prime powers, since three roots (including their ordering) can be chosen independently and assembled coordinatewise.

## Three older mechanisms, one current peer

* [Golden norm Ferrers seed fibers](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md): its split/inert quadratic discriminant gate becomes the centered conic count here, then a separate valuation-square condition at repeated roots. This is a local dictionary, not an identification of the two norms.
* [Marked cubic Paley trace](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_paley_marked_cubic_trace_and_signed_discriminant_20261212.md): a missing single-root value with good discriminant gives an irreducible cubic, hence a marked Frobenius triangle in the cubic extension for p≡3 mod4. A missing three-root value need not be irreducible: one-root targets are the other nonsingular exclusion. Therefore the checksum range cannot by itself assert Paley triangle polarity or the elliptic trace.
* [Prime-power Grassmannian observer](https://github.com/eliottcassidy2000/math/blob/main/research/weil-paper-digest-sierpinski-seams-moore-and-observers.md): truncated power sums distinguish different marked sets only after sufficient reads; here fixing the first two moments prices the possible third, with a critical lift disk depending on multiplicity. The triples are multisets, not the distinct-subset Grassmannian case.
* Peer [current cubic wheel classification](https://github.com/eliottcassidy2000/math/commit/f0b8b4630ae4564159f7078d930ec92e98b6ae66) has all occupied residue classes lifting for the one-root read. Our strengthened three-root read deliberately has a different lift law. This is a sharper obstruction to assuming that a one-point support test determines a joint three-position checksum shape.

## Exact independent replay (JS)

```js
let n=0,cases=0;
const mod=(x,p)=>(x%p+p)%p;
for(const p of [5,7,11,13,17,19,23,29,31]) for(let e=1;p**e<=625;e++){
 const m=p**e, sq=new Set(Array.from({length:p},(_,x)=>x*x%p));
 const chi=x=>mod(x,p)===0?0:sq.has(mod(x,p))?1:-1;
 const image=Array.from({length:m},()=>new Set());
 for(let x=0;x<m;x++)for(let y=0;y<m;y++){
  const A=mod(-x*x-x*y-y*y,m);
  if(A%p)image[A].add(mod(-x*y*(x+y),m));n++;
 }
 let S=1;
 for(let j=1;2*j<e;j++)S+=(p-1)*p**(e-2*j-1)/2;
 for(let A=1;A<m;A++)if(A%p){
  const r=1+chi(-3*A), d=(p-chi(-3)-3*r)/6;
  if(image[A].size!==d*p**(e-1)+r*S)throw Error([p,e,A]);
  cases++;
 }
}
console.log(n,cases); // 1067155, 2488
```

Neither the general range-avoidance theorem, a circuit lower bound, Gilbreath, BSD, nor absolute shtuka follows from this finite-ring range theorem. The unit assumption is essential to the conic count and repeated-root disk proof; singular A is a separate frontier.
