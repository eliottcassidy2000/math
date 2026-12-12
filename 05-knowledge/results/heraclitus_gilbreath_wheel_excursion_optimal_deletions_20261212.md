# Exact deletion cost of a slope-safe mod-six excursion

**Theorem (wheel surrogate, not primes).** Keep 2,3,5,7,11 and then thin the mod-six wheel, with finitely many omissions and with consecutive retained half-gaps differing by at most two. If the longest run of omitted candidates must be exactly r≥1, the least total number of omissions is

    (3r²−2r)/4        if r is even,
    (3r²+2r−1)/4      if r is odd.

Every r occurs. For example a run of 20 costs 290 omissions under this certificate, and a run of 21 costs 341. These are extremal costs **under the two-slope certificate**, not necessary conditions for a wheel thinning to satisfy Gilbreath. This sharpens [Nemenyi's arbitrary safe deletion runs](https://github.com/eliottcassidy2000/math/commit/3b5f30828ecefd38e96a7c8fd273add9a6205d69) and explains a parity distinction that is invisible if the wheel phase is erased.

## Weighted two-state walk

Write p=1 or 2 for the next ordinary half-gap. A legal merged half-gap g is either 0 mod 3, leaving p unchanged, or p mod 3, flipping p to 3−p. Its number of omitted points is the following nondecreasing function, independent of which legal phase was used:

    d(3j)=2j−1;   d(3j+1)=d(3j+2)=2j.

Start in phase 1 at 11, with previous half-gap 2. The cost of a finite excursion that returns to the unthinned wheel is the sum of d(g) over its buckets. The new matrix read is a shortest path on (phase, previous half-gap, target-seen), with entries only when |g'−g|≤2. Forgetting the phase leaves the slope rule intact but loses the odd-run price below. The slope rule guarantees Gilbreath for these surrogates: one difference of the half-gaps is ternary, the next starts at 1 because the preserved prefix begins with half-gaps 1,1,2, and the [exact maximum cone criterion](https://github.com/eliottcassidy2000/math/commit/e9b685aeef9a10e75d3c5a7b9e8c25c6547cc55f) shields the boundary thereafter.

## Lower bound and matching walk

Put S(n)=d(n)+d(n−2)+... stopping before a term with argument <3; set S(n)=0 for n<3. A peak of height G forces all half-gaps at distance j from it, in either direction, to be at least G−2j. Wherever this exceeds 2 the sites exist on both sides, by the fixed prefix and eventual ordinary wheel. Costs are nonnegative and monotone in height.

**Even r.** The smallest peak with d(G)=r is G=3r/2+1. If the actual peak is one higher, the slope lower bound is no smaller. Thus the cost is at least 2S(G)−d(G). To attain it, ascend to G by steps of two, starting at 1 if G is odd and at 4 if G is even. From the preceding 2 and phase 1 either start is legal; at 1,3,5,... or 4,6,8,... the residue cycle is 1,0,2 and phases before them are 1,2,2. The peak flips phase. Now list the earlier ascent weights in reverse order. At each reversed step use the complementary phase to the phase *after* the forward step; this is legal for both loops and flips. At the end the phase is 2, and an ordinary gap 2 resumes the wheel legally. The peak need not be repeated. This realizes exactly the lower ramp.

**Odd r.** Now G=3(r+1)/2 is the unique height with d(G)=r, and this peak is a loop in the phase graph. Both neighbors cannot be G−2: that value has residue 1, and a preceding such bucket requires phase 1 and exits in phase 2, whereas a following such bucket requires phase 1 again. The loop cannot supply the flip. At least one neighbor is therefore at least G−1. On that side use the raised lower envelope G−1,G−3,... instead of G−2,G−4,... . The overall cost is at least S(G)+S(G−1). Ascend to G by steps of two as in the even case; the peak, of residue 0, is reached in phase 2. Descend through G−1,G−3,... down to 1 or 2. The descending residue pattern is 2,0,1, paired with phases 2,1,1, so the descent is legal. Resume with the ordinary 2 or 1, respectively. This attains the raised envelope exactly.

Substitution in d gives the stated quadratics. For a short check, increasing r by 4 raises G by 6 and each S(n) changes by d(n+2)+d(n+4)+d(n+6). Using the three residue formulas above, the even cost difference is 6r+10 and the odd cost difference is 6r+14. The initial costs at r=1,2,3,4 are 1,2,8,10.

## Independent finite replay

This searches the full allowed weighted phase graph with largest run at most r, not a preselected ramp. Each accepting path includes a run of size r and can resume the untouched wheel in one legal next step. The exact proof above is independent of the cutoff.

```js
const d=g=>2*Math.floor(g/3)-(g%3===0?1:0);
function minimum(r){
  const cap=3*Math.floor(r/2)+(r%2?3:2);
  const q=[[0,1,2,0]], seen=new Set();
  while(q.length){
    q.sort((a,b)=>b[0]-a[0]);
    const [cost,p,h,hit]=q.pop(), key=[p,h,hit].join();
    if(seen.has(key))continue;
    seen.add(key);
    if(hit&&Math.abs(p-h)<=2)return cost;
    for(let g=Math.max(1,h-2);g<=Math.min(cap,h+2);g++){
      if(g%3!==0&&g%3!==p)continue;
      q.push([cost+d(g),g%3?3-p:p,g,+(hit||d(g)===r)]);
    }
  }
  throw Error("no path");
}
for(let r=1;r<=80;r++){
  const exact=(3*r*r+(r%2?2*r-1:-2*r))/4;
  if(minimum(r)!==exact)throw Error(r);
}
```

**What this leaves open.** The two-slope condition is sufficient, and [the two-row certificate](https://github.com/eliottcassidy2000/math/commit/1906b55c94f519c0e1f971c2f7ed82432f74e5cc) already covers some contacts outside it. The integer phase obstruction here measures the cost of one certificate. It does not exclude prime omission runs or bound prime gaps.
