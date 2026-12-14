# A linear sieve grows the fifth ramp to a power of the cap

For each fixed 0<ε<1/4 and all sufficiently large X, at least c_ε√X/log X distinct even caps B in [X,2X] support an all-prime-admissible gap word with
    at least 2B + c_ε B^(1/4−ε)
cold comparisons before first hot half-height 4. The two long peaks are equal and the floor is 1. This strengthens the [logarithmic fifth tail](https://github.com/eliottcassidy2000/math/blob/6bdfe915d10ef4de0b884562244b78d9273b1428/research/gilbreath_parabolic_norm_equal_ramps_logarithmic_fifth_tail_20261214.md). The sieve counts integer construction parameters, not actual consecutive-prime strips. No occurrence claim on consecutive primes, and no Gilbreath wall bound.

## The two bad polynomials

Keep the parabolic parameter b=1+t(t−1)/2, the actual cap B=2b, and P=2(b²−1). The four original signed centers are −1/4, P−1/4 (positive), P+9/4, 2P+9/4 (negative). Adding a fifth upslope adds the positive center 2P−1/4. All original opposite collisions at inert primes are forbidden by the primitive norm. Of the new opposite differences, one is 5/2; the other is (9−4b²)/2. Thus at primes p≡3 mod 4 with p>4096 the only bad cases are
    p divides F(t)=(t²−t−1)(t²−t+5).
The two factors differ by 6, and for all such primes their discriminants 5 and −19 are nonzero. At split primes all coincident conditions agree. At inert primes not dividing F(t), any coincident centers also give compatible conditions.

Use L new cold steps following the four mountains, then the hot jump from half-gap L+1 to L+5. As before, choose L a multiple of 105. Its fifth offsets are in the indicated chart, and its one hot offset is 2P+(L+2)(L+3)+6. The cold length is 2B−4+L.

## Exact three-region wheel argument

- For p=2 all labels are even. For odd p≤4096 impose t≡0 mod p, so P=0, the fifth reuses an old image, and the hot endpoint changes at most one residue. The wheels 3,5,7 see the safely checked phase 12. For p≥11 two quadratic images leave at least two holes before the hot endpoint, by the elementary two-character estimate (p−5)/4, or by the single-image count if centers coincide.
- For 4096<p≤z impose the F(t)-sieve only at inert primes. Complete all five quadratic images as an upper bound for occupied residues. After merging compatible collisions, write r≤5 for the number of centers and expand the product of r signed nonresidue indicators. The one-factor sums vanish and [Weil’s complete character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives at most (k−1)√p for a k-factor term with distinct roots. The sum of the coefficients (k−1) at r=5 is 49. Correcting the r roots costs at most r/2. Hence there are at least p/32−49√p/32−5/2 holes, a conservative bound also for r<5 at p>4096. This exceeds one, so the hot endpoint cannot close the last hole.
- For p>z, do **not** sieve F(t). Use only the four original norm-protected charts. The [Hasse bound from the four-ramp result](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md#large-primes-via-hasse) leaves at least (p−39−10√p)/16 holes. Choose L=105 floor(z/(32·105)). For z sufficiently large the bound exceeds L+1 for all p>z, paying for every extra fifth-ramp label and the hot endpoint without a condition on their centers there.

## The sieve has dimension one, not four

Write small-prime congruences as t≡0 mod M, with M the fixed odd primorial through 4096. Let t range in [1.1√X,1.3√X], so its count N is ≍√X (the factor M is a fixed constant) and the cap t²−t+2 lies strictly in [X,2X] for large X. Write T=√X. The excluded roots modulo squarefree d supported on inert p>4096 satisfy
    count(t : d|F(t)) = N ρ(d)/d + O(ρ(d)),
with multiplicative ρ and ρ(p)≤4. This counts full CRT classes exactly to rounding error. The sieve density, for p>4096, is
    g(p)=ρ(p)/p
        =[(1−χ_(-4)(p))/2]·[2+χ_5(p)+χ_(-19)(p)]/p
where at split p the density is zero. The expansion has principal coefficient 1; all other terms are nonprincipal fixed quadratic characters (conductor dividing 380). Equivalently the average of p g(p) on the 144 units mod 380 is 1. The fixed-modulus Mertens theorem in progressions gives
    V(z) = ∏_(p<z)(1−g(p)) ∼ C/log z
and the dimension-one ratio bound
    V(w)/V(z) ≤ [1+O(1/log w)](log z/log w)
with a fixed constant. One may obtain the ratio by partial summation from the fixed-modulus prime number theorem with its classical error; bounded lower cutoffs only alter the constant.

Use the [Iwaniec lower linear sieve](https://www.impan.pl/pl/wydawnictwa/czasopisma-i-serie-wydawnicze/acta-arithmetica/all/37/0/102638/a-new-form-of-the-error-term-in-the-linear-sieve), at level D=T^(1−ε) and threshold z=T^(1/2−2ε). Its lower sieve factor f(log D/log z) is strictly positive, since the ratio exceeds 2. Endpoints p=z may be included by moving the sifting threshold just above z, without changing the ratio or any power. The error sum is O(D log³ D), since ρ(d)≤τ₄(d); this is o(N/log z). Thus at least c_ε T/log T parameters survive. The map t↦B is strictly increasing here. For each surviving t, L≍z=X^(1/4−ε), and L+5≤b for large X. This proves the assertion. It uses neither Schinzel nor a prime-tuple lower bound: sieving out only primes up to z in the *parameter* polynomial is the key distinction.

The next quantitative target is the half-level barrier of this linear sieve. Passing it would need information beyond the standard positive lower function at s>2, or a genuinely sparser forbidden family. A bound for actual prime occurrence is a different and harder target.

## Three independent archive draws

- [Separate prime powers versus the CRT firewall](https://github.com/eliottcassidy2000/math/commit/0e769108915e1fd2214754b1c69567d1d17572ff): separate universality did not give a joint route. Here the joint residue exclusion must be sieved in the *same* parameter.
- [Ternary Golay signed syndrome bridge](https://github.com/eliottcassidy2000/math/commit/bc5e61e3a88cd74dc31bbd0a6bbf906ac12b666e): retaining literal signs is what selects the correct marked syndrome. Here an equality of centers matters only when the signs differ at an inert prime.
- [Marked Richelot and Fano surface audit](https://github.com/eliottcassidy2000/math/commit/c24c123d86fd56ffefac22420f64cb61763d3224): number of marked roots is distinct from genus and degree. This lets the sieve use a degree-four parameter polynomial while the wheel count uses products of up to five distinct linear factors.

## Replay of finite prerequisites

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function c5(x){return [0,1,-1,-1,1][x%5];}
const sq19=new Set(Array.from({length:18},(_,i)=>(i+1)**2%19));
function c19(x){return x%19?(sq19.has(x%19)?1:-1):0;}
let r=0,n=0;
for(let x=1;x<380;x++)if(gcd(x,380)===1){n++;r+=x%4===3?2+c5(x)+c19(x):0;}
if(n!==144||r!==144)throw Error("dimension");
const ps=[],mod=(x,p)=>(x%p+p)%p;
for(let p=2;p<5200;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
for(const p of [3,5,7]){
 const V=new Set([12%p]);for(let i=0;i<p;i++){V.add(mod(i*(i+1),p));V.add(mod(-i*(i+3),p));}
 if(V.size===p)throw Error("tiny phase");
}
let cases=0;
for(const p of ps.filter(p=>p>4096)){
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(let t=0;t<18;t++){
  const f=t*t-t-1,g=t*t-t+5;
  if(p%4===3){
   let roots=0;for(let j=0;j<p;j++)if(mod(j*j-j-1,p)===0||mod(j*j-j+5,p)===0)roots++;
   if(roots!==2+Number(sq.has(5))*2-1+Number(sq.has(mod(-19,p)))*2-1)throw Error("root count");
   if(f%p===0||g%p===0)continue;
  }
  const b=1+t*(t-1)/2,P=2*(b*b-1),U=new Set();
  for(let i=0;i<p;i++){
   for(let j=0;j<3;j++)U.add(mod(j*P+i*(i+1),p));
   for(let j=1;j<3;j++)U.add(mod(j*P-i*(i+3),p));
  }
  if(p-U.size<2)throw Error("complete fifth image");
  cases++;
 }
}
console.log({rootClassAverage:r/n,testedLargeCharts:cases});
```
