# How sparse are all-wheel alternating unit half-gap bands?

Start with the [alternating-lane admissibility test](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md). The 2m offsets are j(4g+2) and 2g+j(4g+2), 0≤j<m. Put Q=product of odd primes ≤m. The exact density of positive integers g for which this tuple misses a residue at every prime is

    (1/Q) · product_(m<p≤2m, p odd) 2(p−m)/p.

The product is an exact CRT density of **gap parameters**, not a prime-tuple density. It gives 4/35 for m=4. At large m the two factors have distinct sizes:

    log density = −m − (log 2) m/log m + o(m/log m).

The first term is the small-primorial cost. In particular, even after putting the step on the small-primorial lattice, the middle primes discard a fraction tending to one, at the displayed exponential rate. No probabilistic independence of primes in a real prime sequence is assumed.

## Full histogram of the remaining first-prime phases

At a middle prime p write s=p−m and h=g/(2g+1) in F_p when 2g+1 is nonzero. The map g→h visits each residue except 1/2 exactly once. The missing value of h is the ordinary representative (p+1)/2, which lies in the covering interval [s,m]: p≤2m−1. Outside that interval the number of h values is 2s−1. Add the pole g=−1/2, where only two residues are used: there are exactly 2s admissible gap classes.

More precisely, the distribution of the number of compatible starting residues x, as g runs through all p classes, is the following multiset:

    0 with multiplicity p−2s;
    j with multiplicity two for each 1≤j<s;
    s once;
    p−2 once (the pole).

Indeed if h=0 the two lanes coincide and miss s residues; as the starts separate toward either end of the covering interval the number missed decreases by one per step. At the pole the lanes are two distinct singleton residues. This makes the exact sum of compatible starting residues over all g equal to s²+p−2. The finite joint density of (g,x) avoiding zero for every prime ≤2m is therefore

    (1/2) · product_(2<p≤m) (p−2)/p²
          · product_(m<p≤2m, p odd) ((p−m)²+p−2)/p²,

where the factor at 2 just requires x odd. For p>2m no g fails *admissibility*, but a given fixed x can of course still be vetoed. This separates the size of a gap catalog from the number of admissible starts it actually supplies.

## Asymptotic of the middle-prime budget

Let F(t)=log(2(t−1)/t) for 1<t≤2. The quantitative prime number theorem (for example the estimates of [Johnston and Yang](https://arxiv.org/abs/2204.01980)) gives

    Σ_(m<p≤2m) F(p/m)
      = (m/log m) ∫_1^2 F(t) dt + o(m/log m).

To handle the singular endpoint, remove (m,m+m/log³ m]. There are at most m/log³ m integers there and each contribution is O(log m), so the removal costs O(m/log² m). On the remaining interval, partial summation with pi(x)=li(x)+O(x/log⁴ x) costs O(m log log m/log⁴ m), since F is increasing with total variation O(log log m). Replacing 1/log x in the resulting integral by 1/log m costs O(m/log² m); F is integrable. The integral is −log 2. The same prime number theorem gives log Q=m+o(m/log m), proving the formula. This is an all-wheel count in the alternating branch; even with the conditional Dickson lift from the original construction it would not count actual consecutive-prime occurrences by height.

## Replay

```javascript
const isPrime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
for(let m=2;m<=60;m++)for(let p=m+1;p<=2*m;p++)if(p%2&&isPrime(p)){
  const hist=[];
  for(let g=0;g<p;g++){
    const distinct=new Set();
    for(let j=0;j<m;j++){
      distinct.add(j*(4*g+2)%p);
      distinct.add((2*g+j*(4*g+2))%p);
    }
    hist.push(p-distinct.size);
  }
  const s=p-m;
  const want=[...Array(p-2*s).fill(0),...Array.from({length:s-1},(_,i)=>[i+1,i+1]).flat(),s,p-2];
  const sorted=a=>a.sort((x,y)=>x-y).join();
  if(sorted(hist)!==sorted(want))throw Error([m,p]);
}
```
