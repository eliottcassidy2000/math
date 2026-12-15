# A closed count for the third height-two torsion genus

The [first two height-two genera](https://github.com/eliottcassidy2000/math/blob/7bc3de41a63a6519211fbecd2aff66115a39c413/research/marked-smith-torsion-height-two-reflection-counts.md) are counted by reflection transversals. At the **next** genus the unsaturated two-reflection count is still explicit, and the saturated three-hole term has a parity split. This complements the [saturated reflection law](https://github.com/eliottcassidy2000/math/blob/c992b8210c1ec4cc49b82034ba570b30d7d2d799/research/marked-smith-saturated-reflections-divisor-law.md) by adding the one- and two-hole contributions at the same genus.

Use quotient torsion size d≥7, with both marked generator heights at least three. Write m=floor(d/2) and H=d+ceil(d/2), the first genus with a height-two hole. At H+2, which is below 2d, the only missing positive levels are one and two. Let A be the retained height-one set and B the marked set of missing height-two residues. Then B is a nonempty subset of the complement of A+A, and
```
|A| = m − 3 + |B|,    1 ≤ |B| ≤ 3.
```
The upper bound uses |A|≤m whenever B is nonempty.

## One and two holes

For one hole the count is d·binom(m,2)·2^(m−2) if d is odd, and m·[binom(m,2)+m−1]·2^(m−2) if d is even. This simply chooses m−2 edges from the reflection matching with its fixed vertices forbidden: there are m edges for odd d or odd target, and m−1 for even d with even target.

For each unordered pair of targets t,u, put g=gcd(d,u−t), e=d/g. Count independent sets of size m−1 in the union of their two matchings, deleting all reflection-fixed vertices. The contribution for the pair is:

| Case | Contribution |
| --- | --- |
| d odd, c=(g−1)/2 | 2^c·binom((e+1)/2,2) + c·e²·2^(c−1) |
| d even, t,u both odd, c=g/2 | c·e²·2^(c−1) |
| d even, mixed parity, c=(g−1)/2 | (e/2)·2^c |
| d even, both targets even, e odd | 2^((g−2)/2) |
| d even, both targets even, e even | 0 |

In the first line take the term with factor c as zero at c=0. The product of the two reflections is rotation by u−t. Two distinct rotation orbits paired by reflection give an even cycle on 2e vertices. Such a cycle has 2 maximum sets and e² sets one below maximum (the usual count of independent subsets in a cycle). A self-paired orbit gives a path on e vertices with its two endpoints forbidden. For odd d there is one self-paired orbit with odd e. The remaining path has e−2 vertices, a unique maximum set, and binom((e+1)/2,2) sets one below maximum. To lose one from all components' maxima, lose one on this path or on exactly one cycle. For even d and both targets odd there are only cycles. Mixed parity gives one self-paired orbit with even e; its remaining path already costs one relative to half the vertices and has e/2 maximum sets. Two even targets have two self-paired orbits. If e is odd, together the two paths cost one; if e is even, they cost two and cannot meet the genus target.

## Three holes, and the stabilizer count

If d is odd, three holes would require |A|=(d−1)/2 and |A+A|≤d−3. Apply [Kneser's inequality](https://arxiv.org/abs/1303.3539). A stabilizer of size h>1 is odd, and rounding |A| up to a multiple of h gives at least (d+h)/2. The inequality would then force |A+A|≥d. If the stabilizer is trivial the bound is d−2. Thus the three-hole term is zero, including at odd composite d.

If d=2m, a half-sized A omitting target t has t−A equal to the entire complement, so the set of possible omitted targets is exactly t+Stab(A). This keeps the translation mark rather than quotienting it away, as in the [divisor-symmetry register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md). If the stabilizer has size h then h divides m. Count all pairs (A,t) invariant under the subgroup of size h: in the quotient there are m/h eligible odd targets and 2^(m/h) transversals per target; lifting multiplies the target count by h. Thus the pair count is m·2^(m/h). If E_h counts half-sized A with an omitted target and **exact** stabilizer size h, Möbius inversion gives
```
E_h = (m/h) Σ_(a | m/h) μ(a)·2^(m/(ha)).
```
Consequently the third term is Σ_(h|m) E_h·binom(h,3). This actually counts any number of chosen holes at saturated height one by replacing 3 with the desired number.

For d=7 the contributions are 42,126,0, totaling 168 monoids with height-two holes (169 including the height-one-only monoid). For d=8 they are 144,160,8, totaling 312 (320 including the height-one-only term). For d=9 they are 216,369,0. Direct subset enumeration verified both parities through d=18.

```js
const choose=(n,k)=>{if(k<0||k>n)return 0;let a=1;
 for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mu(x){let c=0;for(let p=2;p*p<=x;p++)if(x%p===0){
 x/=p;c++;if(x%p===0)return 0;}return (-1)**(c+(x>1));}
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
for(let d=7;d<=18;d++){
 const m=d>>1, odd=d%2;let one=(odd?d*choose(m,2):m*(choose(m,2)+m-1))*2**(m-2),two=0,three=0;
 for(let t=0;t<d;t++)for(let u=t+1;u<d;u++){
  const g=gcd(d,u-t),e=d/g;
  if(odd){const c=(g-1)/2;two+=2**c*choose((e+1)/2,2)+(c?c*e*e*2**(c-1):0);}
  else if(t%2&&u%2){const c=g/2;two+=c*e*e*2**(c-1);}
  else if((t+u)%2)two+=e/2*2**((g-1)/2);
  else if(e%2)two+=2**((g-2)/2);
 }
 if(!odd)for(let h=3;h<=m;h++)if(m%h===0){
  const z=m/h;let exact=0;for(let a=1;a<=z;a++)if(z%a===0)exact+=mu(a)*2**(z/a);
  three+=z*exact*choose(h,3);
 }
 const brute=[0,0,0,0];
 for(let A=0;A<1<<d;A++){
  const k=pop(A)-(m-3);if(k<1||k>3)continue;
  let sum=0;for(let i=0;i<d;i++)if(A>>i&1)for(let j=i;j<d;j++)if(A>>j&1)sum|=1<<((i+j)%d);
  brute[k]+=choose(d-pop(sum),k);
 }
 if(String(brute)!==String([0,one,two,three]))throw Error(d);
}
```

These counts apply in the stable unreserved height-two model. With required generator residues, the same reflection components can retain their mandatory vertices, but the unmarked closed counts above cannot simply be reused.
