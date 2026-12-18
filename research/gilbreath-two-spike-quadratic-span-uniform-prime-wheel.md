# Quadratic-span prime-wheel admissibility for arbitrarily long two-spike lags

The [two-spike relocation](https://github.com/eliottcassidy2000/math/blob/53a80dea1c4ee98517c331cb1d14056a303a578d/research/fermat-gilbreath-unbounded-first-zero-lag-two-spike-cones.md) has first-zero depths K and 2, for arbitrarily large K, with every unsigned cell equal modulo 2d. The earlier prime-tuple construction chose a primorial depending on K. It is not necessary: **C=15,d=3 works on every prime wheel for every K≥3**, including the unedited base and both edited words. The edited span in actual prime units is **3K²+33K+90**. This is endpoint admissibility; infinitely many consecutive-prime realizations still require Dickson.

## Exact criterion for fixed C,d to work at every K

The necessary and sufficient conditions for simultaneous admissibility of all three words at every K≥3 are:

1. 3 divides d and 15 divides C.
2. Every odd prime dividing d also divides C.
3. If 7 does not divide d, then C/d modulo 7 is neither 1 nor 3.

In particular C=15,d=3 is componentwise smallest for a fixed pair working at every depth. For infinitely many depths there is even an admissible unit step: **C=3,d=1, K≡4 mod 105**. At any prescribed modulus m one can scale C and d by a fixed multiple of m, independent of K. Admissibility is preserved under scaling: at primes dividing the scale all offsets collapse to one residue, and at other primes scaling permutes residues.

## Derivation

Use half-offset units: multiplying all endpoints by 2 does not change coverage at an odd prime. Define Q(j)=jC+d j(j−1)/2. The exact endpoint sets are:
     
    Base: Q(0),...,Q(K), Q(K+1)+2d, Q(K+2)+(2−K)d.
    A:    Q(0), Q(1), Q(2)+2d,...,Q(K)+2d,
          Q(K+1)+4d, Q(K+2)+(4−K)d.
    B:    Q(0),...,Q(K), Q(K+1)+2d, Q(K+2)+(4−K)d.

At p=2 all endpoints in prime units are even. At odd p dividing d, all endpoints are jC modulo p. For all K these miss a class exactly when p divides C. If p does not divide d, divide offsets by d. For p≥11 each main quadratic image misses (p−1)/2 classes. A has at most four exceptions outside its shifted image, and B and the base at most two each, so each set misses at least one class. This is why the wheel no longer grows with K.

At p=3,5,7 and p∤d the replay checks every C/d and every K mod p once K≥p, when the ordinary prefix in each set covers a full period. The A prefix j=2,...,K may not cover the full period at K=p, but the longer same-residue choice K+p does. The table therefore uses K≥2p. Shorter K with the same residue can only delete some of the periodic-prefix residues, and cannot add any unless they are among the same exceptional endpoints. The intersection over all K mod p is empty at 3, {0} at 5, and {0,2,4,5,6} at 7. These imply the listed conditions, and checking K≡4 separately gives the unit-step example.

The original tape sums to (K+2)C+d[K(K−1)/2+K+3]; the edit adds 2d, and multiplying by 2 gives the stated span. To enforce consecutiveness under Dickson, use the same CRT nonendpoint guard as in the [two-spike proof](https://github.com/eliottcassidy2000/math/blob/53a80dea1c4ee98517c331cb1d14056a303a578d/research/fermat-gilbreath-unbounded-first-zero-lag-two-spike-cones.md). This improves the size of the desired prime-offset shape, not the number of composite guards needed or the leading wall at prime 2.

## Exact small-wheel replay

```js
function check(p,K,C,d){
 const g=Array.from({length:K+2},(_,i)=>C+i*d);
 g[K]+=2*d;g[K+1]=C+d;
 return [-1,1,K+1].every(edit=>{
  const R=new Set([0]);let s=0;
  for(let i=0;i<g.length;++i){s=(s+g[i]+(edit===i?2*d:0))%p;R.add(s);}
  return R.size<p;
 });
}
const all=(p,K)=>Array.from({length:p},(_,C)=>C).filter(C=>check(p,K,C,1));
for(const [p,answer] of [[3,[]],[5,[0]],[7,[0,2,4,5,6]]]){
 const observed=Array.from({length:p},(_,C)=>C)
  .filter(C=>Array.from({length:p},(_,r)=>2*p+r).every(K=>check(p,K,C,1)));
 if(observed.join()!==answer.join())throw Error('uniform classification');
}
for(const [p,K,C] of [[3,4,0],[5,4,3],[7,4,3]])if(!all(p,2*p+K%p).includes(C))throw Error('unit scale');
```
