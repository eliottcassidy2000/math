# Safe append gaps for a lowered cap can fragment exponentially

For a fixed incoming right edge a=(a₀,…,aₙ₋₁), test a nonnegative integer half-gap x by starting y₀=x and setting y_(i+1)=|y_i−a_i|. The outgoing cap is maxᵢ y_i. For a threshold H call x safe if every carry is at most H, including x. These thresholds ask about the complete new edge, not whether its terminal apex equals one. This distinguishes cap verification from the [one-step wall safety ceilings](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b1f241671394686fa442d716c480fa1cf37d24/research/gilbreath-exact-incoming-height-reset-190819-prime-appends.md).

**Theorem.** For n≥2 the safe half-gaps occupy at most **2^(n−2)+1** maximal intervals of consecutive integers. This bound is sharp, even if only positive gap probes are allowed and the edge must come from a positive integer gap tape. At cap at least the old maximum the safe set is trivially [0,H]; the fragmentation concerns strict lowering.

## Bound by reversing the folds

Start with all terminal states {0,…,H}. For a fold with entry a take the preimage under x↦|x−a| and intersect with {0,…,H}. Read the folds backward. Track the number b of adjacent indicator changes in {0,…,H}. The first inverse set is an interval reaching H (or empty or full), with at most one change. If a≤H, the fold stays in {0,…,H} and maps adjacent sites to adjacent sites; each old indicator change has at most two preimages, so b becomes at most 2b. If a>H, the fold is monotone; the old changes produce at most b changes and crossing the H boundary adds at most one. Thus in all cases the new count is at most max(1,2b). After n folds, b≤2^(n−1); the number of runs of ones is at most floor(b/2)+1. Restricting to positive probes cannot increase that count.

## Sharp examples and prime windows

Let H₀=2^(n−1), and use the edge (H₀/2,H₀/4,…,1,H₀+1) at threshold H₀. The descending folds send the input in [0,H₀] to its distance from the odd integers: on each unit cell the last carry interpolates between 0 on odd sites and 1 on even sites. This follows by repeatedly reflecting an interval about its midpoint before applying the next fold. Every earlier carry is automatically within cap. The last fold passes the threshold exactly at the even sites. To attain the same number of components on positive probes, increase the first and last entries and the threshold each by one. On the new domain [1,H₀+1], the carries before the last fold are those of input x−1; the final test again requires the carry 1. Every odd x in that domain is safe.

Every edge used here is realized by a positive integer gap tape: its source, read from the right, has at distance j the entry sum_(i=0)^j binom(j,i)a_i. Absolute differences are left minus right on this decreasing tape, and Pascal subtraction gives exactly the desired right edge. Common scaling multiplies the cap, its accepted points, and the source tape. On any finite union of marked prime offset patterns, a scale divisible by all primes not exceeding the number of offsets makes the enlarged union admissible; larger primes cannot be exhausted. This is not a general theorem of consecutiveness.

There is a literal consecutive-prime example for n=3. The common old half-gap tape is (27,9,6), so the old edge is (6,3,15). At cap 12, the positive safe set is exactly {6,12}, while 3 and 9 give cap 15. Each of those four continuations occurs on actual consecutive primes:

| First prime | Actual next half-gap | New cap |
|---:|---:|---:|
| 577667 | 3 | 15 |
| 3598157 | 6 | 12 |
| 5257277 | 9 | 15 |
| 23348179 | 12 | 12 |

The [two-cap mirror decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/67d62f0520e1935a459b51532e242395b881ba66/abstract-concepts/gilbreath-two-cap-probes-remove-hidden-height-mirror.md) concerns two independent probes of one edge with one unknown coefficient. Here the edge is fixed and fully specified, yet its cap-threshold response can have exponentially many alternating bands. The [balanced collar Gray family](https://github.com/eliottcassidy2000/math/blob/3b1f1fbaf789f2912d6ae606606dfdeefb1bcf6e/research/gilbreath-balanced-collar-maximal-gray-fibers.md) uses the same elementary midpoint fold in a different inverse problem. None of these statements changes the current checks on the 21 receipts or provides a failure starting at prime 2.

## Exact replay
```js
const cap=(a,g)=>{let m=g;for(const c of a){g=Math.abs(g-c);m=Math.max(m,g);}return m;};
const eq=(a,b)=>{if(String(a)!==String(b))throw Error(JSON.stringify([a,b]));};
for(let n=2;n<=11;n++){
 const H=2**(n-1), a=Array.from({length:n-1},(_,i)=>H/2**(i+1));
 a.push(H+1);
 for(let g=0;g<=H;g++)eq(cap(a,g)<=H,g%2===0);
 ++a[0];++a[n-1];
 for(let g=1;g<=H+1;g++)eq(cap(a,g)<=H+1,g%2===1);
}
const P=[
 [577667,577721,577739,577751,577757],
 [3598157,3598211,3598229,3598241,3598253],
 [5257277,5257331,5257349,5257361,5257379],
 [23348179,23348233,23348251,23348263,23348287]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let i=0;i<4;i++){
 const p=P[i],found=[];
 for(let q=p[0];q<=p.at(-1);q++)if(prime(q))found.push(q);
 eq(p,found);
 const g=p.slice(1).map((v,j)=>(v-p[j])/2);
 eq(g,[27,9,6,3*(i+1)]);
 const e=[];for(let x=g.slice(0,3);x.length;x=x.slice(1).map((v,j)=>Math.abs(v-x[j])))e.push(x.at(-1));
 eq(e,[6,3,15]);eq(cap(e,g[3]),i%2===0?15:12);
}
```
