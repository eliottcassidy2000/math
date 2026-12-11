# Erdős #52: the first collisions in a translated multiplication table

The [Conjectures.io target for Erdős #52](https://conjectures.io/problems/erdos52-erdos-52) asks for a near-quadratic sumset or product set for arbitrary finite integer sets. Here is an exact edge result for translated integer intervals, not a proof of that conjecture. For A=[N,N+H]∩Z with N>0, the greatest integer translation at which two distinct unordered products agree is
```
N_* = floor((H−1)²/4),   H≥3.
```
Inside any fixed linear-width strip N_*−TH≤N≤N_*, the number of **translations** with a collision is
```
sqrt(H) Σ_(0≤j<2T) (j+1) sqrt(T−j/2) + O_(T,ε)(H^ε),   T>0 fixed.
```
All but O_(T,ε)(H^ε) of these translations lose exactly one element from the maximal product-set size. Large translates with all products distinct are familiar in the arithmetic-progression setting; [Xu and Zhou](https://doi.org/10.19086/da.84267) study the opposite, uniform lower-bound problem for entire progression product sets. The additional here is the sharp endpoint, the square-gap classification, and the count of distinct translations across the first linear-width band.

## The sum difference is a hard gap parameter

Suppose two distinct pairs of offsets in [0,H] have common translated product. Their sums cannot be equal, since equality of both sum and product would recover the same two offsets. Let the larger offset sum be s, the smaller s−λ with integer λ≥1. Expanding around N shows that Nλ is the product of the smaller-sum offsets minus the product of the larger-sum offsets.

At a given sum s, the minimum possible offset product is max(0,H(s−H)); at sum s−λ its maximum is floor((s−λ)²/4). For s≤H this difference increases with s. For s≥H the unfloored upper bound decreases, since its derivative is (s−λ)/2−H≤−λ/2. Subtracting the integer term H(s−H) lets us take the floor after this comparison. If λ>H the maximal difference is already negative at s=λ, and no positive translation can collide. Otherwise
```
N ≤ floor((H−λ)²/4)/λ.
```
The right side is largest for λ=1, and the bound is attained by the larger pair (0,H) and the balanced smaller pair with sum H−1. The same inequality for a positive rational normalized translation N=u/v in lowest terms forces λ to be a multiple of v (because Nλ is an integer). Hence an integer progression with relative shift u/v has no collision above floor((H−v)²/4)/v when v≤H, or anywhere positive when v>H.

## The complete one-gap chart

For N>floor((H−2)²/4)/2 necessarily λ=1. The smaller-sum pair lies strictly inside the larger-sum pair: if its lower endpoint c were no larger than the lower endpoint a of the larger-sum pair, its offset product c(s−1−c) would be at most c(s−c)≤a(s−a), by monotonicity on [0,s/2]. Equality at either shared endpoint is also impossible for a positive translation. Write the smaller pair as (a+p,a+q) with 1≤p≤q. The larger pair is then (a,a+p+q+1). A direct expansion yields the exact parametrization
```
N = pq−a,      a≥0,       p+q+1+a≤H.
```
Every such triple gives one distinct coincidence of two unordered factor pairs. The two pairs are allowed to include a repeated factor (p=q).

If N>floor((H−2)²/4), the chart forces a=0 and p+q=H−1. Thus all collision translations in this uppermost strip are exactly
```
N = N_*−k²          if H−1 is even,
N = N_*−k(k+1)      if H−1 is odd,
```
with integer k≥0 and restricted to that strip. Each of these loses exactly one product; all other translations there retain every unordered product.

## Count the distinct bad translations in a linear strip

Put J=H−1, use p+q=J−j and d=q−p, so 0≤a≤j and d≡J−j mod 2. For fixed T and H→∞, the strip N_*−TH≤N≤N_* is contained in the one-gap regime. Its deficit condition reads
```
N_*−N = (J²−(J−j)²+d²−(J mod 2))/4 + a ≤ TH.
```
It forces bounded j. For every fixed integer 0≤j<2T and every a∈[0,j], the number of d is sqrt(H) sqrt(T−j/2)+O_T(1), from one of the two parities. The boundary j=2T, when integral, has at most O_T(1) choices. Larger j contribute nothing for large H. This first counts witness triples, not different N.

If two triples give equal N, their squared differences satisfy
```
d²−d'² = (J−j)²−(J−j')²−4(a−a').
```
If j=j' and a=a', this is the identical triple. If just the j agree, the right side is a fixed nonzero O_T(1). If they differ, it is a nonzero O_T(H) integer for all sufficiently large H. Factoring the left side as (d−d')(d+d') and using the elementary divisor bound gives O_(T,ε)(H^ε) duplicate pairs in total, since there are only finitely many (j,a,j',a') choices at fixed T. The count of distinct collision translations therefore has the stated main term and error. A translation with exactly one collision edge loses exactly one product from binom(H+2,2); all others with collisions are among the exceptional duplicates. This is a near-injective edge census, not an estimate in the dense collision region near N=0.

## Three interfaces and replay

- [The sharp Fermat near-square slot](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b) similarly separates an admissible arithmetic coordinate from its first actual hit. Here the edge is fully parameterized rather than certified by a CRT sieve.
- [The Pollock thin-strip near-injectivity proof](https://github.com/eliottcassidy2000/math/commit/a1f0ab9eb24b936a3a80335b86d97a73f42b4c87) controls actual collisions by counting pairs, not by estimating a worst fiber. Here a difference of squares bounds those equal images; the target sets are unrelated.
- [The sharp Pollock common-step law](https://github.com/eliottcassidy2000/math/commit/b81ac7d8149c38b41e2c3c7bd050fa4a792aef8e) retains the ordered small gaps before passing to a limit. Keeping the integer sum difference here makes every larger gap disappear at the edge.

The replay directly compares all products against the one-gap chart at 6,838 small translations, including 806 tests of the square-gap strip. The larger translation counts illustrate the asymptotic, not a substitute for the divisor argument.

```javascript
function replay(){
 const assert=p=>{if(!p)throw Error("replay")};
 const top=H=>Math.floor((H-1)**2/4), half=H=>Math.floor((H-2)**2/4)/2;
 function actual(H,N){
  let C=0;const m=new Map();
  for(let i=0;i<=H;i++)for(let j=i;j<=H;j++){
   const value=(N+i)*(N+j),n=m.get(value)||0;
   C+=n;m.set(value,n+1);
  }
  return C;
 }
 function shapes(H,lo,hi){
  const m=new Map();
  for(let p=1;2*p+1<=H;p++)for(let q=p;p+q+1<=H;q++)for(let a=0;a+p+q+1<=H;a++){
   const N=p*q-a;if(N>=lo&&N<=hi)m.set(N,1+(m.get(N)||0));
  }
  return m;
 }
 let translations=0,collisions=0,topStrip=0;
 for(let H=3;H<=54;H++){
  const hi=top(H)+2,lo=Math.max(1,Math.floor(half(H))+1),m=shapes(H,lo,hi);
  for(let N=lo;N<=hi;N++){
   const k=actual(H,N);assert(k===(m.get(N)||0));++translations;collisions+=k;
   if(N>Math.floor((H-2)**2/4)){
    const z=top(H)-N,j=H-1;
    const expected=z>=0&&Array.from({length:H},(_,i)=>i).some(i=>z===i*(i+(j%2)));
    assert(k===Number(expected));++topStrip;
   }
  }
  assert(actual(H,top(H))>0&&actual(H,top(H)+1)===0);
 }
 const diagnostic=[];
 for(const H of [200,800,3200,12800]){
  const T=2,hi=top(H),m=new Map();
  for(let j=0;j<=2*T+1;j++){
   const S=H-1-j;
   for(let d=S%2;d<=Math.ceil(2*Math.sqrt(T*H))+4&&d<=S-2;d+=2)
    for(let a=0;a<=j;a++){
     const n=(S*S-d*d)/4-a;
     if(n>=hi-T*H&&n<=hi)m.set(n,1+(m.get(n)||0));
    }
  }
  diagnostic.push([H,m.size,m.size/Math.sqrt(H),[...m.values()].filter(x=>x>1).length]);
 }
 return {translations,collisions,topStrip,diagnostic};
}
console.log(replay());
```
