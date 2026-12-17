# Width-thirteen Gilbreath: no universal signed gap comparison

The [sharp width-thirteen four-gram result](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md) pins the first and last four positive half-gaps and the directed four-gram multiset. Can a single fixed sign read `sgn(g_i-g_j)` recover the first depth at which the leftmost difference is not 1? **No, even if the read returns all three outcomes and both members of every competing pair must share a start phase at every prime.** This is a lower bound on a fixed bank, not an adaptive lower bound or a proof about either actual pair of consecutive-prime windows.

Two independently useful comparisons become incompatible as a universal probe:

* On the span-242 pair only slots 5 and 9 swap. Every other value is at most 8, while the two values swapped are 16 and 61. The only sign that changes is (5,9). Their first failures are 6 and 4.
* On the span-182 pair, (5,9) does not change sign: it compares 10 to either 9 or 8. Yet their first failures are 8 and 6. Both failures occur strictly inside the window, so the lower bound does not rely on treating the censored outcome as a separate depth.

The same marked position matters in two different ways: in the first record it compares the order of the two largest operands, and in the second it compares a small change on the same side of the reference. This is the first-hit distinction from the Collatz discussion: resolving an earlier crossing needs a correctly chosen named comparison, not merely the same positional ruler across different records. Within these two records the fixed bank using signs (5,9) and (7,8) works; the global two-read upper bound is not asserted.

The numbers in the witness are positive half-gaps; full prime-offset positions are their doubled partial sums. The cardinalities of the union of offset residues for p=2,3,5,7,11,13,17,19,23 are respectively (1,2,4,6,9,10,11,12,14) and (1,2,4,6,9,11,14,13,16). The physical unions have just 16 and 18 points. Thus a common start is possible at every prime for each competing pair. As in the prior four-gram work, separated copies followed by distinct CRT guards for unwanted sites give conditional consecutive-prime realizations under Dickson; the test below is unconditional for the wheel model only.

## Exact replay (Node.js or browser console)

```js
const cases = [[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3],8,6],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]];
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]))};
const record=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join(":")).sort()];
function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
const occ=w=>{let s=0;return [0,...w.map(x=>s+=2*x)]};
const p=[2,3,5,7,11,13,17,19,23];
const signals=cases.map(([a,b,d,e],k)=>{
 eq(record(a),record(b));eq([depth(a),depth(b)],[d,e]);
 const u=[...new Set([...occ(a),...occ(b)])];
 eq([u.length,Math.max(...u)],[[16,182],[18,242]][k]);
 eq(p.map(q=>new Set(u.map(t=>t%q)).size),[[1,2,4,6,9,10,11,12,14],[1,2,4,6,9,11,14,13,16]][k]);
 return a.flatMap((v,i)=>a.flatMap((w,j)=>i<j&&Math.sign(v-w)!==Math.sign(b[i]-b[j])?[String([i+1,j+1])]:[]));
});
eq(signals[1],["5,9"]);
eq(signals[0].filter(s=>signals[1].includes(s)),[]);
if(!signals[0].includes("7,8"))throw Error("two-bank witness");
```
