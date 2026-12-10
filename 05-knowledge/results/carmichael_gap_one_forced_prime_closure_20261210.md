# A unique minimum with no neighbor one grade up needs at least thirteen odd primes

This follows [the four-prime insertion result](https://github.com/eliottcassidy2000/math/commit/8c84199ee1ca937d054c3e2537cf6ffa62b14e0d). We change to the stronger **gap** hypothesis, not just insertion isolation. Fix an odd part D of a totient, and suppose there is a unique support S of minimum cost b=v₂(φ(u)) for odd representatives u with odd totient part D. If grade b+1 is unoccupied, S contains at least **13 distinct odd primes**. If v₃(u)≥3 the lower bound is **17**. The odd representative must respectively exceed 10^76 or 10^126. These are finite necessary conditions on the minimum-support cost-gap problem, not claims about the best classical bounds for Carmichael’s totient conjecture.

## Why the forced roster can grow

For an odd prime p put f(p)=(p−1)/2^v₂(p−1) and write R=u/rad(u). Given S, D=R∏f(p). We use the exact exchange test from the preceding result.

- If q=1+2d is prime and d divides R, a missing q can enter at cost +1 by spending d, so q must already be in S. Since d has all prime factors in S and q∤d, an exponent-one q could be removed at lower cost; thus q² divides u. This propagates certified reservoir factors even when other exponents are unknown. It is the cost-gap analogue of a classical [Carmichael–Klee prime forcing step](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38).
- The preceding result supplies 3²,7²,43². In the v₃(u)=2 branch, 13 is forced by the cost-one switch 3→13: their odd demands are 1 and 3, and the switch consumes exactly the residual 3, so no unsupported 3 remains. If 13 had exponent one it could be deleted using the presence of 3. Thus 13² divides u. This use of a cost-one **exchange**, not an insertion, is why the new result does not assert the same bound under insertion isolation alone.
- If v₄₃(u)≥3, keep an extra 43 in the certified reservoir. If v₄₃(u)=2, the cost-neutral switch 43→5419 must already be blocked by 5419 being present: its demand is 3²·7·43 and the 43 refund is 3·7. This spends the single residual 43 exactly and leaves only supported factors. The square of 5419 is forced because its odd demand uses only retained primes.
- With v₄₃(u)=2, when v₇(u)=2,3,4 the neutral two-for-one switch {7,43}→q forces respectively q=8429,58997,1238917. The refund is 3²·7; the entering demand is respectively 7²·43, 7³·43, 3·7⁴·43. The switch uses the full residual 7 and 43 coordinates after refund; no unsupported prime is left over. When v₇(u)≥5, q=14407 is instead forced by the unit insertion with demand 3·7⁴. These q all contribute their squares: each has all odd demand factors in the retained support if q alone is deleted.

Now start each of the ten branches with its certified squares. Each round enumerates divisors of the certified reservoir and adds all primes of the form 2d+1 up to 10^6. Every addition is a proved necessity. Stopping at this bound does not assert closure without the bound, and primes supplied by direct exchanges can exceed it.

| v₃ | v₄₃ | v₇ | Forced primes | Digits of mandatory divisor |
|---|---|---|---:|---:|
| 2 | ≥3 | any | 14 | 95 |
| 2 | 2 | 2 | 13 | 77 |
| 2 | 2 | 3 | 16 | 107 |
| 2 | 2 | 4 | 15 | 99 |
| 2 | 2 | ≥5 | 15 | 96 |
| ≥3 | ≥3 | any | 17 | 127 |
| ≥3 | 2 | 2 | 18 | 135 |
| ≥3 | 2 | 3 | 25 | 205 |
| ≥3 | 2 | 4 | 27 | 227 |
| ≥3 | 2 | ≥5 | 28 | 235 |

The weakest branch already forces these thirteen squares: 3,7,13,43,79,547,3319,5419,6163,8429,36979,42667,258847. For example the forcing chains include f(79)=3·13, f(6163)=3·13·79, and f(258847)=3·7·6163. The square closures alone do not assert that any remaining roster can be globally minimal.

## Reproduction

In the second coordinate of the script, a value of 3 or 5 in a lower-bound branch means at least that value. All sieve indices and multiplication cutoffs are exact small integers; mandatory divisor lengths use BigInt.

~~~js
const B=1000000;
const isp=new Uint8Array(B+1).fill(1);isp[0]=isp[1]=0;
for(let p=2;p*p<=B;p++)if(isp[p])for(let q=p*p;q<=B;q+=p)isp[q]=0;
function forced(start, extras){
 const S=new Set(start), rounds=[];
 for(;;){
   const A=[...S].sort((a,b)=>a-b); A.push(...extras); A.sort((a,b)=>a-b);
   const newP=new Map();
   function walk(i,odd,factors){
     const q=2*odd+1;
     if(isp[q]&&!S.has(q)&&!newP.has(q))newP.set(q,factors);
     for(let j=i;j<A.length;j++)if(2*odd*A[j]+1<=B)walk(j+1,odd*A[j],[...factors,A[j]]);
   }
   walk(0,1,[]);
   if(!newP.size)break;
   const row=[...newP].sort((a,b)=>a[0]-b[0]);
   rounds.push(row);for(const [q] of row) S.add(q);
 }
 const forcedDivisor=[...S,...S,...extras].reduce((a,p)=>a*BigInt(p),1n);
 return {rounds, count:S.size, digits:forcedDivisor.toString().length};
}
const result=[];
for(let a of [2,3]) {
  const init=a===2?[3,7,13,43]:[3,7,43], add=a===3?[3]:[];
  result.push([a,">=3","any",forced(init,[...add,43])]);
  for(const [b,q] of [[2,8429],[3,58997],[4,1238917],[5,14407]]){
    result.push([a,2,b,forced([...init,5419,q],[...add,...Array(b-2).fill(7)])]);
  }
}
for(const p of [3,7,13,43,5419,8429,58997,1238917,14407]){
 for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("bad seed: "+p);
}
const expect=[[14,95],[13,77],[16,107],[15,99],[15,96],[17,127],[18,135],[25,205],[27,227],[28,235]];
for(let j=0;j<result.length;j++) {
 const [a,k,i,{count,digits}]=result[j];
 if(count!==expect[j][0]||digits!==expect[j][1])throw Error([a,k,i,count,digits]);
}
console.log(result.map(([a,k,i,o])=>[a,k,i,o.count,o.digits]));
~~~
