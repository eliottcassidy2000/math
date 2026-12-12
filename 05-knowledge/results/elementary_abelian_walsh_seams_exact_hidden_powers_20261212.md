# Walsh seams: every integral hidden power of an elementary abelian register

**Proved for the split character observer on a regular elementary abelian port action.** This is not the cyclic observer and not a closed-word trace statistic. It applies to the Walsh sectors in [Euler’s Klein-four return problem](https://github.com/eliottcassidy2000/abstract-structures/commit/e92bd6431f631c0af475d1c27e5395bfca8364d4), but concerns a commuting transport rather than the return depth of arbitrary boards.

Take G=(C_p)^d, O=ℤ_p[ζ_p], uniformizer π=ζ_p−1; for p=2 take π=−2. Choose g₁,…,g_d generating G and t_i=g_i−1. Write R=O[G]. Read all marked character eigenvalues of an element of R, each modulo π^k, with no division by p. Let K be the hidden kernel in R/π^k R. For α in {0,…,p−1}^d define |α|=Σ α_i and t^α=∏ t_i^α.

**Theorem.** In the marked t-basis, for every j≥1 the ideal K^j is the span of

    π^max(0,jk−|α|) t^α  modulo π^k,

one generator for each α. The number of hidden residue-field digits in this power is Σ_α min(k,max(0,|α|−(j−1)k)). The nilpotence index is 1+ceil(d(p−1)/k), with index one if d=0. For multiple identical regular orbits, the same powers hold entrywise for the matrix ideal.

### Exact reading: a weighted filtration, not a rational decomposition

In one variable evaluate the Newton polynomials N_b(g)=∏_(0≤i<b)(g−ζ_p^i), b=0,…,p−1, at the p roots. The value matrix is lower triangular and every entry in column b is divisible by π^b. On its diagonal every root difference has valuation exactly one, so dividing column b by π^b gives a lower triangular unimodular matrix. Tensor these matrices over all d variables. Thus the character read vanishes at precision π^k iff the coefficient c_α of ∏_i N_(α_i)(g_i) has v_π(c_α)+|α|≥k. A Newton polynomial of degree b is t^b plus lower terms whose coefficients at t^a are divisible by π^(b−a), since 1−ζ_p^i is divisible by π. This unitriangular change and its inverse preserve every weighted level. Therefore we may impose the same criterion in the t-basis.

### Exact product: distribute the local weights

Let F_w be the O-span of π^max(0,w−|α|) t^α in R. It is a multiplicative filtration: the relation (1+t_i)^p=1 replaces t_i^p by terms binom(p,b)t_i^b, 1≤b<p, all of total weight at least p because v_π(p)=p−1. Hence products of weights ≥u and ≥v have weight ≥u+v. Conversely each basis generator of F_(jk) factors into j elements of F_k. Distribute the chosen t_i occurrences among j bins, then fill any bin below weight k by π factors. The number of π factors available is exactly the shortage when |α|≤jk; when |α|≥jk fill with t's alone. No exponent need wrap since each final α_i≤p−1. Thus F_k^j=F_(jk), and reducing modulo π^k gives the formula.

For p=2,d=2 (the four-port regular Klein group), at mod 2 there are three hidden character digits, their pairwise products generate precisely the one bit t₁t₂, and every product of three hidden corrections vanishes. By contrast the regular **cyclic** four-port observer has square-zero kernel mod 2. The two port groups have the same size but not the same hidden composition. At mod 4 the Klein-four hidden ideal is already square-zero. For odd p the statement uses individual character evaluations over the splitting ring O at precision π^k, not the smaller observer using only rational cyclotomic factors or a substitution of p^k for π^k.

This gives a finite seam principle: what is invisible to every split sheet comes with a filtration that controls exactly how it can reappear in products. Neither this nor the independent finite trace-word result asserts descent of absolute Frobenius across arithmetic places.

### Replay of all powers for the Walsh case

The code propagates the valuation of every basis coordinate by e_S e_T=2^|S∩T| e_(S∪T); here e_S=∏_(i∈S)(1−g_i), whose signs are irrelevant. Compares 5,208 coefficients at all depths tested, through d=7, k=5.

```js
const pop=x=>x.toString(2).replaceAll("0","").length;
const N=7,K=5;let checks=0;
for(let r=1;r<=N;r++)for(let k=1;k<=K;k++){
 const masks=Array.from({length:2**r},(_,i)=>i), e=masks.map(S=>Math.max(0,k-pop(S)));
 const step=a=>{const b=masks.map(()=>k);for(const S of masks)for(const T of masks)b[S|T]=Math.min(b[S|T],a[S]+e[T]+pop(S&T));return b;};
 let z=e;
 for(let j=1;j<=1+Math.ceil(r/k);j++){
  for(const S of masks){if(z[S]!==Math.min(k,Math.max(0,j*k-pop(S))))throw Error([r,k,j,S,z[S]]);checks++;}
  z=step(z);
 }
}
console.log(checks);
```
