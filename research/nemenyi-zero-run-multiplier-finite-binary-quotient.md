# Zero-run digit multipliers are exactly finite binary quotients

Call a real tape eligible if it eventually has decimal digits 6 or 7, has arbitrarily long late runs of 6, and has infinitely many 7s. The problem is to classify integers m>=1 for which at least one eligible x has m x eventually in {6,7} as well.

**Exact theorem.** Such an x exists if and only if m=1 mod 3 and there are positive finite integers A,B with ordinary decimal digits in {0,1} satisfying m A=B. Equivalently, one may remove all trailing decimal zeros from m and test a positive cycle through the zero carry state in the right-to-left multiplication graph. A shortest certificate uses at most floor(m/9)+1 carry steps (after removing trailing decimal zeros from m). In particular the exceptional multipliers on the actual prime-half-gap tape are contained in this *decidable* set, rather than only a quotient-Cantor cover. This is a necessary condition for any particular tape; it is an existence equivalence only when that tape is freely chosen.

## Necessity and sufficiency

Consider a late tail at a shifted decimal point. An arbitrarily long run of 6 makes its fractional value approach 2/3. The output remains in the closed interval [2/3,7/9]. The only residue of 2m/3 in that interval is 2/3, so m=1 mod 3. In the late binary deviations u_i, v_i from 6, the equality after subtracting the integral baseline gives a bounded integer carry c_i with

    m u_i + c_(i+1) = v_i + 10 c_i.

Precisely c_i = m sum_(j>=0) u_(i+j)10^(-j-1) - sum_(j>=0) v_(i+j)10^(-j-1). Hence 0<=c_i<=floor(m/9). A sufficiently long zero run at i gives c_i=0, since the first summand is strictly below 1 and the second is in [0,1/9]. Choose two such zero-carry positions separated by at least one nonzero input digit, possible by the two eligibility hypotheses. Telescoping the carry identity between them proves that the corresponding finite binary input and output words satisfy mA=B, with A>0. This is an *exact* zero-return certificate, not a numerical approximation by an infinitely long mantissa.

Conversely choose an integer block length l at least the number of digits of B and A. Place either the padded binary integer A or a zero block into each l-digit block of an infinite input, with arbitrarily long strings of zero blocks and infinitely many copies of A. Multiplication sends each block independently to B or zero with no overlap. Restoring baseline 2/3 preserves 6/7 on both tapes because m=1 mod 3. Aperiodic choices give irrational x; fair independent choices even give a family of Hausdorff dimension log(2)/(l log(10)) with eligibility almost surely (fixed disjoint cylinder blocks). One need not assume the input has isolated individual ones.

## Finite carry decision and exact census

Remove trailing zeros from m; this has no effect on the property. The least significant nonzero digit of A is necessarily 1; after removing its trailing zeros too, B's units must be 1. Thus the normalized m must end in 1. On state c=0,...,floor(m/9), append an input bit b=0 or 1 from the right. Retain the edge to floor((c+mb)/10) exactly when (c+mb) mod 10 is 0 or 1. From 0 insist that the first bit is 1, then breadth-first search for a positive return to 0. A shortest such path visits no nonzero carry twice. This yields the finite length bound, an integer witness and an exact rejection certificate when the zero state is unreachable.

For normalized m<=10^7 satisfying m=1 mod 3, the **98** survivors by decimal length are

| digits | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| count | 1 | 1 | 2 | 5 | 12 | 25 | 52 |

Minimal input witnesses can have eleven digits even at this range. The first normalized m with a digit in 2,...,7 that survives is

    1097911 * 1011111101 = 1110110000010011.

It cannot be written with signed decimal coefficients in {-1,0,1}: converting such a signed expansion to ordinary nonnegative digits only produces digits in {0,1,8,9}, because the borrow is 0 or 1. Thus a single-defect signed-expansion test would miss this legitimate multi-bit excursion.

Replay (ordinary exact integer arithmetic, the small state graph uses safe JS numbers; products are verified with BigInt):

```js
function witness(m){let start=Math.floor(m/10);if(start===0)return "1";let queue=[start],prev=new Map([[start,[0,1]]]);for(let i=0;i<queue.length;i++){const c=queue[i];for(let b=0;b<=1;b++){let s=c+m*b;if(s%10>1)continue;let d=Math.floor(s/10);if(d===0){let w=String(b);let p=c;while(p!==0){let [parent,bit]=prev.get(p);w+=bit;p=parent;}return w;}if(!prev.has(d)){prev.set(d,[c,b]);queue.push(d);}}}return null;}
let hist={},unusual=[],max=0;
for(let m=1;m<=10000000;m+=30){
  let w=witness(m);
  if(w===null)continue;
  w=w.replace(/^0+/,"");
  const B=String(BigInt(m)*BigInt(w));
  if(!/^[01]+$/.test(B))throw Error("bad witness");
  const d=String(m).length;
  hist[d]=(hist[d]||0)+1;
  max=Math.max(max,w.length);
  if(/[234567]/.test(String(m)))unusual.push([m,w,B]);
}
if(JSON.stringify(hist)!=='{"1":1,"2":1,"3":2,"4":5,"5":12,"6":25,"7":52}')throw Error("census");
if(max!==11||unusual.length!==1||unusual[0][0]!==1097911)throw Error("extrema");
```

## A finer mantissa gap and unbounded power intervals

The finite certificate implies the simpler quotient condition
m in 10^Z (K/K), with K={1+sum_(j>=1) b_j 10^(-j): b_j in {0,1}}.
It also follows directly from normalizing any sufficiently late zero-run tail of the two tapes.

For y/x>1 in K/K let n>=1 be the first differing digit, delta=10^(-n). Their common prefix p lies between 1 and 10/9-10delta/9. The sharp first-difference endpoint inequalities are

    8 delta/(10-9 delta) <= y/x-1 <= 10 delta/9.

Indeed the smallest possible numerator increment is 8delta/9 above a denominator at most p+delta/9; the maximal ratio uses p=1 and a zero lower tail. Both bounds are attained by infinite endpoint words. The intervals for successive n are disjoint. Together with decade scaling this gives the exact forbidden open bands

    10 delta/9 < t-1 < 8 delta/(1-9 delta),  delta=10^(-n), n>=1,

for any t>1 in 10^Z K/K. The case n=1 uses the next-decade lower endpoint 9 instead of a first difference at n=0. These are guaranteed gaps (there may be more gaps inside each allowed band).

Let M be a 0/1 positional multiplier with at least two marks, highest exponent L, and gap h from its highest to its second-highest mark. Set gamma=M/10^L; 1+10^(-h)<=gamma<=1+(10/9)10^(-h). For every r>=0 with h>r and every positive integer k satisfying

    (10/9)10^r < k <= 7*10^r,

M^k cannot preserve an eligible tape. To see this set delta=10^(r-h). Bernoulli gives gamma^k-1 >= k10^(-h)>10delta/9. Exponentiation gives gamma^k-1 <= exp((70/9)delta)-1 < 8delta/(1-9delta), coefficient by coefficient (the exponential linear coefficient is less than 8, and subsequent ratios less than 9). This is the forbidden band just proved. These are **intervals** of excluded powers, including multiples of 10 and powers with irrelevant units digits. For instance, for highest gap h>=2 the entire range k=12,...,70 is excluded, regardless of all lower taps. For h>=3 the entire range k=112,...,700 is excluded. No precision calculation beyond the first physical gap is involved.

For the actual binary half-gap sequence u_i=((p_(i+1)-p_i)/2) mod 2, Shiu's consecutive-prime strings theorem [J. London Math. Soc., DOI 10.1112/S0024610799007863](https://doi.org/10.1112/S0024610799007863) gives arbitrarily long zero runs; Dirichlet gives infinitely many switches (both prime classes modulo four are infinite). Therefore all of the exclusions apply to that real-prime encoding. No analogous zero-run fact for pi is established here; this does not prove the original digit conjecture.

## Repository structural crossovers

- [Single broken cyclic tournament seam](https://github.com/eliottcassidy2000/math/commit/fa0f785e784f44ba8851b283f7fe9e2e2d122c0b) removes a dyadic height and checks the remaining *entire* mantissa to construct a marked physical tournament. Here we remove decimal zero shifts and require an exact return certificate rather than a mere mantissa band.
- [Mersenne mantissa rays and perfect-number offsets](https://github.com/eliottcassidy2000/math/commit/328a48e6ce71af7166f4b17907691d8a80050668) uses two opposite contact changes whose joint correction depends on separation; the carry graph likewise distinguishes a two-tap correction from the multi-bit packet required by 1097911. The analogy is about preserving named interactions, not an equality of counts.
- [March Irving–Omar versus endpoint transfer and blue pairs](https://github.com/eliottcassidy2000/math/commit/fa98429e6a0188f9820e04403e888f53d10d397c) separates cycle-cover observables and named endpoint paths. The zero-return condition here is stronger than mere survival of a recurrent component: an actual positive cycle must pass through one specified carry vertex.

