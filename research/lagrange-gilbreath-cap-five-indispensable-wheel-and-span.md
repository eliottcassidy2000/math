# Every prime through 17 is indispensable for the cap-five cooling wheel

[Cauchy's cap-five bound](https://github.com/eliottcassidy2000/math/blob/cc90a94e43b39b56de92668a78c81511c9444183/05-knowledge/results/cauchy_gilbreath_cap_five_all_prime_admissibility_20261212.md) puts the final possible normalized 3 at depth 30 and gives an admissible extremizer. The wheel behind that bound is not just sufficient: **each of its six odd prime tests is independently necessary**, even if every larger prime is screened. Also a height 3 at depth 29 needs a prime span of at least **178**; at depth 30 the span is exactly **216**, if the window exists. These are bounds on an actual consecutive-prime cone with ordinary gaps at most 10, not bounds on arbitrary gaps or the infinite Gilbreath wall.

## An exact word compiler

For a word of n half-gaps in [1,5], let D take adjacent absolute differences. At depth at least two the apex cannot be 4: the [extremal palette](https://github.com/eliottcassidy2000/math/blob/68f1d219138f30e084c763f77746c51ccc2360eb/research/lagrange-gilbreath-extremal-palette-prime-cap-three-depth-four.md) would require only gaps 1 and 5, and mod 3 forces alternation on that palette for primes above 3. Thus D² is bounded by 3. An apex 3 forces D² to use only 0 and 3, again by the extremal palette. This applies trivially also if the apex is already in D². Every D¹ value is in [0,4]. A jump of 3 and all other jumps 0 or 3 force D¹ to use {0,3} or {1,4}. The first case forces every raw gap into a single class mod 3. For {1,4} or {2,5} this exhausts the three prime residues in two steps, and the singleton {3} has no jump. Thus only {1,4} survives. This makes the gap word a walk on the 5-cycle 1–2–3–4–5–1. Put bit 1 on a 1↔5 edge. Its complement is irrelevant at any positive depth; directly, D²/3 is the XOR difference of the edge word. Pascal parity on the edge word at depth n−2 now reads the apex 3 exactly. The cycle is only the comparison record. Keep prefix sums separately for the wheel and span.

For a candidate word, store the occupied residues of the running half-gap sums, including 0. Doubling does not change whether all residues are occupied at an odd prime. Advancing a letter just ORs one bit per prime; a full mask cannot be repaired by extension. This is an exact state enlargement of the comparison-only staircase, complementary to [fixed-depth support phases](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md).

Modulo primes 3 through 17, there are 12 surviving oriented walks of length 31 and two of length 32. Neither length-32 survivor has odd apex parity, and none extends to length 33. For actual primes at most 17 the gap 113→127 interrupts every forward cone before 32 gaps. This recovers the earlier all-depth 31 cutoff. The following independent length-32 countermodels each fail exactly the single stated odd prime screen. Each has apex 3 by direct absolute differences, and also passes 2 because all prime offsets are even. Larger primes above 33 cannot be exhausted by 33 sites.

| Omitted prime | Half-gap word | Ordinary span |
|---|---|---:|
| 3 | `12123234321515454323215154543454` | 198 |
| 5 | `12121215151543234323454512151543` | 182 |
| 7 | `12123432151512151515432121515451` | 170 |
| 11 | `12123432345454323454545123451515` | 210 |
| 13 | `12343215154515154515454543234323` | 210 |
| 17 | `15454545151512151512343212345454` | 206 |

Consequently among arguments that only require all the marked sites to avoid zero modulo a chosen set of primes, there is a unique inclusion-minimal wheel proving depth-31 cooling: {3,5,7,11,13,17}. The witnesses are wheel models for their respective incomplete prime sets, not consecutive-prime examples.

## Span is a second input

All odd primes through 31 suffice for widths 26 to 31. The exact number of oriented admissible words and the extremal ordinary spans among their hot apexes are:

| Depth | Number | Minimum span | Maximum span |
|---:|---:|---:|---:|
| 25 | 376 | 142 | 204 |
| 26 | 214 | 150 | 202 |
| 27 | 132 | 160 | 210 |
| 28 | 36 | 174 | 216 |
| 29 | 18 | 178 | 216 |
| 30 | 2 | 216 | 216 |

These counts are of gap words, not weighted starts. The span endpoints are attained within the admissible model only. For the bounds to apply to actual primes smaller than a wheel modulus, check the finite initial prefix separately: the primes starting at 3 and ending at 113 give only 28 gaps before the 14-gap, so at depths 28–30 there is no exception starting at an odd prime at most 31.

## Replay

```js
const P=[3,5,7,11,13,17,19,23,29,31];
const A=w=>{for(;w.length>1;w=w.slice(1).map((x,i)=>Math.abs(x-w[i])));return w[0]};
const check=(b,m)=>{if(!b)throw Error(m)};
const witnesses=["12123234321515454323215154543454","12121215151543234323454512151543","12123432151512151515432121515451","12123432345454323454545123451515","12343215154515154515454543234323","15454545151512151512343212345454"];
for(let j=0;j<6;j++){
 const w=[...witnesses[j]].map(Number), h=[0];
 for(const g of w)h.push(h.at(-1)+g);
 check(w.length===32&&A(w)===3,"apex");
 check(P.every((p,i)=>(new Set(h.map(s=>s%p)).size===p)===(i===j)),"exact dropped prime");
}
function census(Q){
 let rows=[],st=[{w:[],s:0,m:Q.map(()=>1)}];
 while(st.length){
  const next=[];
  for(const {w,s,m} of st)for(let g=1;g<=5;g++){
   if(w.length&&![1,4].includes(Math.abs(g-w.at(-1))))continue;
   const y=s+g,b=Q.map((p,i)=>m[i]|1<<(y%p));
   if(b.some((z,i)=>z===((2**Q[i]-1)|0)))continue;
   next.push({w:[...w,g],s:y,m:b});
  }
  const h=next.filter(x=>A(x.w)===3).map(x=>2*x.s);
  rows.push([next.length,h.length,h.length?Math.min(...h):null,h.length?Math.max(...h):null]);
  st=next;
 }
 return rows;
}
const small=census(P.slice(0,6)),full=census(P);
check(small[30][0]===12&&small[31][0]===2&&small[31][1]===0&&small[32][0]===0,"small wheel");
check(JSON.stringify(full.slice(25,31).map(r=>r.slice(1)))===JSON.stringify([[376,142,204],[214,150,202],[132,160,210],[36,174,216],[18,178,216],[2,216,216]]),"span census");
```
