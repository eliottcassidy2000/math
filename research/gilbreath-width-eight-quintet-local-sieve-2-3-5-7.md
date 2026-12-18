# A complete small-prime constant-term sieve for width-eight quintets

In a width-eight moment collision with four pinned endpoints, the five free sites on the two sides have equal first four power sums. By Newton identities their monic integer root polynomials F,G differ only by a nonzero constant Δ. This note gives a lift-aware arithmetic filter that can be imposed *before* any absolute-difference sign checks:

* The two unordered residue multisets agree modulo 2, 3 and 7. At each of these primes, the valuation of Δ is at least the largest multiplicity of any residue in that common multiset. In particular **504 always divides Δ**.
* At 5 there is an exact dichotomy. Either the multisets agree, with the same multiplicity bound on v₅(Δ), or each side is concentrated at a single residue, with the two residues distinct and 5 not dividing Δ. In particular if either quintet uses more than one residue mod 5, **2520 divides Δ**.
* More generally the multiplicity bound applies at *every* prime already known to divide Δ. This lets a search price the actual residue partition, not just the fact that a prime is present.

## Proof and replay

The finite statement is about split monic polynomials of degree 5 over F_p, allowing repeated roots. For p=2,3,7, their four nonleading, nonconstant coefficients uniquely determine the constant. At 5 the only collisions are between (X−a)^5, a∈F₅. Below is a direct exhaustive certificate which multiplies each of the binomial(p+4,5) sorted root multisets once. This does not assume the moment equations retain their converse at primes 2 or 3: the integer Newton identities were applied *before* reduction.

```js
for(const p of [2,3,5,7]){
 const T=new Map();let n=0,pairs=0;
 function walk(a,lo,F){
  if(a.length===5){
   n++;
   const key=F.slice(1,5).join(','),group=T.get(key)??[];
   for(const [b,G] of group){
    if(F[0]===G[0])throw Error('different multisets with identical polynomial');
    if(p!==5||a.some(x=>x!==a[0])||b.some(x=>x!==b[0]))throw Error('unexpected collision');
    pairs++;
   }
   group.push([a,F]);T.set(key,group);return;
  }
  for(let u=lo;u<p;u++){
   const G=Array(F.length+1).fill(0);
   for(let j=0;j<F.length;j++){
    G[j]=(G[j]+(p-u)*F[j])%p;
    G[j+1]=(G[j+1]+F[j])%p;
   }
   walk([...a,u],u,G);
  }
 }
 walk([],0,[1]);
 if(pairs!==(p===5?10:0))throw Error('count');
}
```

Once p divides Δ, reduction makes F and G identical, hence the two residue multisets coincide by unique factorization over F_p. If residue a occurs m times, evaluate G at any root x of F in that class. Then exactly m factors of G(x)=∏(x−y) are divisible by p. As G(x)=±Δ, its valuation is at least m. Maximizing over classes proves the claimed strengthening. Pigeonhole gives v₂≥3, v₃≥2 and v₇≥1, or 504; the nonexceptional mod-5 case adds one or more factors of 5.

This filters the quintet core itself. It does **not** extend the gap-140 exclusion on its own and makes no assertion about prime realizability. It is compatible with the [separate sign-tape symmetry veto](https://github.com/eliottcassidy2000/math/commit/38462f91199df0a9d600a98be128c4cdd076cb8e): the two tests use different data.
