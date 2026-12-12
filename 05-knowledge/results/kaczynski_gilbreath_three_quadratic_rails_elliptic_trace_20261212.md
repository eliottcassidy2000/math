# Three quadratic wheel rails read an elliptic trace, with sharp prime threshold 19

2026-12-12. Extends [Euler's two opposed quadratic ramps](https://app.slack.com/archives/C0CR5PHT4LR/p1797062325689899). Each rail is assumed geometrically legal without wrap, and its full-prime-clock residue test must be a nonsquare discriminant. The result addresses those marked affine constraints jointly, not existence of such ramps in genuine prime gaps.

Let ℓ be an odd prime and let the three discriminants be f_i(r)=λ_i(r−a_i), with nonzero λ_i and distinct roots a_i in F_ℓ. Let N be the number of shared starting residues for which all three are nonsquares. Write χ for the quadratic character (χ(0)=0), Λ=λ_1λ_2λ_3, and let a_ℓ=ℓ+1−#E(F_ℓ) for the elliptic curve E:y²=∏(x−a_i). Then

    8 N = ℓ − sum_(i<j) χ(λ_i λ_j) + χ(Λ) a_ℓ
          − sum_i product_(j≠i)(1−χ(f_j(a_i))).

Proof: expand product_i(1−χ(f_i(r))) and sum over r. A single linear character sums to zero; a product of two distinct linear factors has sum −χ(λ_iλ_j); the cubic term is −χ(Λ)a_ℓ before taking its minus sign in the expansion. Then subtract the three root terms because r with a zero discriminant is not legal. One can also check the pair sum directly by normalizing roots to 0 and 1 and counting solutions to y²=x(x−1) via (2x−1−2y)(2x−1+2y)=1. The split among roots is a necessary correction; using only the elliptic trace here can overcount.

**Sharp uniform threshold.** For every ℓ≥19, *all* triples of distinct-root affine discriminants have a common nonsquare starting residue. Equivalently all eight nonzero sign profiles occur on every triple of distinct affine roots. Hasse and the root correction bound give 8N≥ℓ−15−2 sqrt(ℓ)>0 for ℓ>25. At ℓ=19 and 23 the exact minima are 1. For each odd prime below 19 some triple and profile fail; in particular 17 cannot replace 19. The small verification normalizes the roots to (0,1,t) by an affine transformation, and tests all eight prescribed sign vectors. Changes in nonzero slopes amount precisely to changes in these sign vectors.

```js
const expect=[0,0,0,0,0,0,1,1];
for(const [j,p] of [3,5,7,11,13,17,19,23].entries()){
 const square=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 let min=Infinity;
 for(let t=2;t<p;t++)for(let m=0;m<8;m++){
  let n=0;
  for(let x=0;x<p;x++){
   const v=[x,(x-1+p)%p,(x-t+p)%p];
   if(v.every((y,i)=>y!==0&&square.has(y)===Boolean(m>>i&1)))n++;
  }
  min=Math.min(min,n);
 }
 if(min!==expect[j])throw Error('minimum at '+p);
}
```

The third comparison contributes a genus-one term not present in the two-rail count. This does not turn a modular wheel into a prime pattern theorem: all three walks must still fit their actual ordered no-wrap chambers.
