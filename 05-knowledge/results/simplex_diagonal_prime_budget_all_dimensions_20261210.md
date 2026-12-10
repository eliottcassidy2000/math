# The diagonal simplex prime budget in every dimension

December 10, 2026. **Theorem (analytic tail and exact finite certificate).** Let d≥3, A>B≥d, and q≥2 be integers. If binom(A,d)=q^d binom(B,d), then q has at least floor(d/2)+1 distinct prime factors. The assertion is an obstruction, not a construction or an exclusion of all diagonal power multipliers. In dimension 3 only the known prime-power exclusion is needed. This develops the [primary-slot theorem](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md), [the bounded-shift scan through dimension 12](six_and_eight_simplex_primary_factor_exclusion_20261210.md), [Parmenides's even-root refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796887104878499), and [the odd-root cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796886780928889). Dimensions 4–159 are verified by exact integer replay; the tail d≥160 is proved uniformly.

## A sharper slope cap

Let H=d−1, X=2A−H, Y=2B−H, and P(Z)=∏(Z+s) over s=−H,−H+2,…,H. Write δ=qY−X>0 as in the earlier note, so Y≥m=d+1. With z=Y^(−2), define g(z)=(∏_(s>0)(1−s²z))^(1/d). It is the geometric mean of d positive affine functions (the remaining factors are ones), hence concave on [0,m^(−2)]. For odd d the unpaired central shift contributes another factor one. Its secant slope from 0 yields
    (1−g(z))/z ≤ m²(1−g(m^(−2))) < C,
where C is the first positive integer with (m²−C)^d < P(m)m^d. The code chooses C before m². Since P(X)^(1/d)≤X and P(X)=q^dP(Y), this yields δ<Cq/Y, or
    2δ A < Cq²+Hδ.

If q has at most k=floor(d/2) primary factors, its largest primary L=p^a forces A≥L^d≥q² by the [slot theorem](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md). It follows that δ<C if q²≥H (use qY>2q²−H) and also if q²<H (use Y≥d+1). Prime powers are already excluded, so q≥6. When H<72 the same argument with qY>2q²−H gives the additional bound δ<36C/(72−H). These strict bounds yield the integer scan limit M in the code.

## Primary-size witnesses, with no search over bases on nonroots

At a nonroot, q divides P(−δ). Factor the small numbers |s−δ| and collect their valuations by prime. Each prime contributes either 1 or one of its primary powers below the resulting exponent cap. Fix a possible largest primary L. For each eligible prime retain only its largest power ≤L. The product U of the k largest retained powers is an upper bound on any base with this L and at most k distinct primes. In particular
    2δ L^d < C U²+Hδ
is necessary. It is safe to pad the product with 1 when too few primes remain, and safe to use a maximizing product that does not actually attain L: this only enlarges the feasible set.

On a root, partition q=ab as in Parmenides's refinement: a collects exactly the primary factors dividing at least one nonzero offset s−δ; all other primary factors go into b. If b were even, all d−1 remaining factors after extracting qY would have 2-valuation below v₂(q) and Y is odd, contradicting the identity after division by q. The root shift is odd, so q is even and its 2-primary factor is forced into a. For every prime of b, the valuations of the surviving factors qY+s−δ equal the offset valuations. Therefore b^(d−1)|Y·|P′(−δ)|, and δ b^(d−2)< C·a·|P′(−δ)|. Use the least common multiple of the nonzero offsets as an upper bound for a to enumerate odd b. Reject any b-primary dividing an offset. After fixing b and the 2-primary factor of a, reserve their places in the prime budget, and apply the same largest-primary test to the remaining slots. This enlarges the base bound again, since it does not enforce the exact inequality for that individual a.


For **odd d on a root**, P(Y)/Y is integral since P has the central root zero. After cancellation, the product of the d−1 surviving terms equals q^(d−1)P(Y)/Y. If a primary p^a exactly dividing q divides none of the nonzero offsets, each of those terms has valuation below a, a contradiction. Thus on an odd root each primary itself divides some nonzero offset. In particular the bound L≤H+δ now applies to all cases except even roots.

## Distinct-integer packing

The primary factors are distinct integers. Put R=q²/L^d. For L≥k we have
    R ≤ ((L)_k/L^k)^2 ≤ exp(−k(k−1)/L),
where (L)_k=L(L−1)…(L−k+1). The first expression is increasing in L, so any bound for L gives an exact integer test. Indeed q is at most the product of the k largest integers ≤L, and d≥2k. For L<k, q≤L!, and L! / L^k ≤ exp(−(L−1)/2)·L^(−(k−L)) ≤ exp(−(k−1)/2). Hence R≤exp(−(k−1)), or for odd d the same bound divided by L. By the slot and slope bounds, every candidate must satisfy
    2δ < CR + Hδ/L^d.                         (∗)

## The uniform tail

For d≥160 we have C≤d²/2. Indeed P(d+1)=2^d d!, the integral bound d!≥(d/e)^d gives C≤(d+1)²−2d(d+1)/e+1, and e<3 gives the assertion.

On an even root, the a part divides 2·lcm(1,…,H), since all nonzero offsets are even of magnitude ≤2H. For n≥1, lcm(1,…,n)≤4^n: every prime whose maximal power crosses from ceil(n/2) to n contributes a factor to binom(n,floor(n/2)), which is at most 2^(n−1) for n≥2. Induction proves the bound. Also |P′(−δ)|≤2^H H!, and summing log by an upper integral gives H!≤H^(H+1)e^(1−H). Thus the even-root inequality gives
    b^(d−2) < 5CH·((16/5)H)^H,
using e>5/2. This implies b<4d: it is sufficient that (5/4)^H>10d^4, since C≤d²/2 and H<d. The latter holds at 160 by the integer check below and persists (the logarithmic derivative of its ratio is log(5/4)−4/d>0). Every even-root primary is therefore <4d.

Write E=k(k−1)≥d(d−4)/4. If L<k, or if L≤4d, the packing inequalities imply R≤exp(−(d−4)/16). Consequently CR<1: the integer test 8^156>3^156·12800^16 proves this at d=160 with e>8/3, and (d²/2)·exp(−(d−4)/16) is decreasing thereafter. Since H/L^d≤H/2^d<1/4, (∗) is impossible. This covers even roots and the other shifts with δ≤d. In the remaining cases we have L≤H+δ<2δ, giving
    CR/δ ≤ C exp(−E/(2δ))/δ ≤ 2C/(eE) ≤ 4d/(e(d−4)) < 7/4.
The middle inequality maximizes t·e^(−t) at t=1. Adding H/L^d<1/4 contradicts (∗). This proves the tail.

## Exact finite replay

For d=4,…,159 the code first tries the distinct-integer bound with the derived ceiling for L; for an even root this ceiling takes the maximum of H+δ and the upper bound for b computed from δ b^(d−2)<C·amax·|P′(−δ)|. On failure or in the small dimensions it performs the per-prime primary-size test described above. All cases are excluded; after d=20 none needs the fallback. The final output is dimension 159 with an empty fallback list.

```js
const abs=Math.abs, min=Math.min, B=BigInt;
const cmp=(a,b)=>a<b?-1:a>b?1:0;
function valuations(values,take){
 const f=new Map();
 for(let n of values){
  for(let p=2;p<=n;p++){
   if(p*p>n)p=n;
   let e=0;while(n%p===0){n/=p;e++}
   if(e)f.set(p,take(f.get(p)||0,e));
  }
 }
 return f;
}
function powers(f){return [...f].map(([p,e])=>[p,Array.from({length:e},(_,i)=>B(p)**B(i+1))]);}
function test(d,z,C,pool,fixed){
 const f=fixed.reduce((a,b)=>a*b,1n), fmax=fixed.reduce((a,b)=>a>b?a:b,1n), k=Math.floor(d/2)-fixed.length;
 if(k<0)return;
 const candidates=new Set(pool.flatMap(([,a])=>a));if(fixed.length)candidates.add(fmax);
 for(const L of candidates){
  if(L<fmax)continue;
  const top=pool.map(([,a])=>a.filter(v=>v<=L).at(-1)||1n).sort((a,b)=>cmp(b,a));
  const U=top.slice(0,k).reduce((a,b)=>a*b,f);
  if(2n*B(z)*L**B(d)<C*U*U+B((d-1)*z))throw Error(["primary test inconclusive",d,z,String(L)]);
 }
}
function verify(d){
 const H=d-1,m=d+1,k=Math.floor(d/2),D=B(d),S=Array.from({length:d},(_,i)=>2*i-H);
 const anchor=S.reduce((a,s)=>a*B(m+s),1n)*B(m)**D;
 let c=1;while(B(m*m-c)**D>=anchor)c++;
 const C=B(c);
 const cheap=C<=2n**B(k-1+d%2)&&4*H<2n**D;
 const M=H<72?min(c-1,Math.floor((36*c-1)/(72-H))):c-1, cache=new Map(), fallback=[];
 for(let z=1;z<=M;z++){
  const root=(z<=H&&(H-z)%2===0), parts=S.map(s=>abs(s-z)).filter(Boolean);
  let L=H+z, f, amax, derivative;
  if(root&&d%2===0){
   f=valuations(parts,Math.max);
   amax=[...f].reduce((u,[p,e])=>u*B(p)**B(e),1n);
   derivative=parts.reduce((a,v)=>a*B(v),1n);
   while(B(z)*B(L+1)**(D-2n)<C*amax*derivative)L++;
  }
  if(cheap&&L<k)continue;
  if(!cache.has(L)){
   let P=1n;for(let j=0;j<k;j++)P*=B(L-j);
   cache.set(L,[P*P,B(L)**B(2*k)]);
  }
  const [P,Q]=cache.get(L);
  if(cheap&&C*P<=B(z)*Q)continue;
  fallback.push(z);
  if(!root){test(d,z,C,powers(valuations(parts,(a,b)=>a+b)),[]);continue;}
  if(d%2===1){test(d,z,C,powers(valuations(parts,Math.max)),[]);continue;}
  const two=f.get(2);f.delete(2);
  for(let b=1;B(z)*B(b)**(D-2n)<C*amax*derivative;b+=2){
   const bf=valuations([b],Math.max);if([...bf].some(([p,e])=>e<=(f.get(p)||0)))continue;
   const fixed=[...bf].map(([p,e])=>B(p)**B(e)), pool=powers([...f].filter(([p])=>!bf.has(p)));
   for(let a=1;a<=two;a++)test(d,z,C,pool,[2n**B(a),...fixed]);
  }
 }
 return fallback;
}
if(5n**159n<=4n**159n*10n*160n**4n||8n**156n<=3n**156n*12800n**16n)throw Error("tail guards");
for(let d=4;d<160;d++){
 const fallback=verify(d);
 if(fallback.length||d===159)console.log({d,fallback});
}
```
