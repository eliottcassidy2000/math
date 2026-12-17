# Sharp native normalization and integral Smith data for exact-conductor tournament slices

[Euler's exact-conductor energy board](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md) clears the projector denominators by φ(Q) on a top modulus Q. That suffices, but is not generally the smallest factor, and repeating each coordinate over the top fibers is unnecessary. Here is the sharp scale and the complete nonunit structure of the integer map. The reductions all start from the **same** named tape; no independently centered lower-modulus table is introduced.

Let c divide Q. Write n=φ(c), g=φ(Q), and B=g/n. For each exact prime power p^a in c, put
```
b(p,a) = p−1 if a=1, otherwise p.
D = product of the b(p,a).
```
If 2 divides c exactly once, the primitive-conductor slice vanishes, since U(2) is trivial. Otherwise the **least positive integer making the entire top-level projector integral is B D**, not necessarily g. At conductor c itself the least multiplier is D. For c=1 the empty product is one and the top projector has denominator B.

## Proof by local fiber matrices

On U(p^a), the exact-conductor projector is identity minus averaging along the fibers of reduction to U(p^(a−1)), using the trivial group for a=1. On each such fiber, size b, its integer clearing is L_b=bI−J, with J the all-ones matrix. The Chinese remainder theorem gives the tensor product of these local projectors for exact conductor c. At the top level, one first sums the tape over each size-B fiber to U(c), applies the native projector, then pulls back and divides by B. Thus a matrix entry of the top projector is an integer divided by B D. Choose a pair of distinct points inside one common fiber on each prime axis. The numerator is exactly ±1 (the empty product gives 1 for c=1). This proves optimality of the denominator for arbitrary integer tapes, not just for a chosen prime error vector.

This also formalizes the distinction between [the sparse clean-port tests](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md) and the integer comparison: the conditions “coordinate lines sum to zero” specify the **saturation**, not necessarily the lattice reached by the cleared projector.

## The exact lattice reached inside that saturation

On one b-fiber, the target zero-sum lattice is primitive. In the coordinates e_i−e_b, the columns of L_b generate the all-ones vector together with b times every basis vector: subtract the last column from each earlier one. Hence the nonzero Smith factors are one 1 and b−2 copies of b; there is one free cokernel direction in the full b-dimensional target.

There are n/D disjoint tensor blocks. On each, tensor the local unimodular changes of basis: the nonzero diagonal entries are every product of local nonzero factors, with their multiplicities. These diagonal entries specify the torsion directly as cyclic summands even if not in divisibility order; to obtain standard invariant factors sort the valuations at each prime separately and then align them. The saturation is the tensor of the primitive local zero-sum lattices, and the rank is
```
(n/D) product_p (b(p,a)−1).
```
The index inside the saturation is
```
product_p b(p,a)^[(n/D)(b(p,a)−2) product_(q ≠ p) (b(q,a_q)−1)].
```
The top-level integer clearing has the same nonzero Smith factors: the fiber sums are surjective on integral tapes and the pullback embeds primitively. This matches the old [marked seam Smith principle](https://github.com/eliottcassidy2000/math/blob/9ee5fc27a8c9aebfdaad09a2d17977c1333cc4e7/05-knowledge/results/hardy_marked_tiling_tensor_seam_rank_and_smith_20261212.md): rational ranks do not pay for all integral comparisons.

## One smaller unweighted board per conductor

Use the native integer vector z=D E_c d_c on U(c), where d_c is the fiber-sum tape and E_c is the exact-conductor projector there. The [unweighted score switch](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) gives a triangle deficit
```
||z||² = (D²/n) sum_(cond χ=c) |Σ_(a∈U(Q)) d(a) conjugate χ(a)|².
```
Thus this compiler needs n anchor pairs rather than g, with no replication of equal fiber values. This is not a lower bound on all possible tournament compilers. At c=45, n=24, D=12, and the nonzero Smith factors are four 1s, two 4s and six 12s. With Q=360 the top projector needs exactly scale 48 rather than 96, and the native board uses 24 pairs rather than 96. Euler's φ(Q)-scaled top-board deficit is 16 times the native deficit. Neither lattice optimization proves a prime-error growth bound or GRH.

## Replay: compare every projector entry with Möbius inversion for Q≤80
```js
const r=(()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>Array.from({length:n},(_,j)=>j).filter(j=>gcd(j,n)===1).length;
function fac(n){let a=[];for(let p=2;p<=n;p++)if(n%p===0){let q=1;while(n%p===0){n/=p;q*=p;}a.push([p,q]);}return a;}
const mob=n=>{const x=fac(n);return x.some(([p,q])=>p!==q)?0:(x.length%2?-1:1);};
const ds=n=>Array.from({length:n},(_,j)=>j+1).filter(j=>n%j===0);
let checked=0,zero=0;
for(let Q=1;Q<=80;Q++){
 const G=Array.from({length:Q},(_,i)=>i).filter(i=>gcd(Q,i)===1),g=G.length;
 for(let c of ds(Q)){
  const f=fac(c),N=phi(c),D=f.reduce((a,[p,q])=>a*(q===p?p-1:p),1),B=g/N;
  let min=g;
  for(let x of G)for(let y of G){
   const lhs=ds(c).reduce((a,e)=>a+((x-y)%e===0?mob(c/e)*phi(e):0),0);
   let h=1;for(let [p,q] of f){
    if((x-y)%(q/p)!==0){h=0;break;}
    h*=((x-y)%q===0?(q===p?p-1:p)-1:-1);
   }
   if(lhs!==N/D*h)throw Error("kernel");
   min=gcd(min,Math.abs(lhs));checked++;
  }
  const vanishes=f.some(([p,q])=>p===2&&q===2);
  if(vanishes)zero++;
  if(g/min!==(vanishes?1:B*D))throw Error("denominator");
 }
}
return {checked,zero};
})();
if(r.checked!==260975||r.zero!==92)throw Error("case count");
console.log(r);
```
