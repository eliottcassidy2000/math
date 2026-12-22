# Complete Cartesian shore banks: exact online and offline multicover prices

**PROVED** for named independent tuple registers. Extends [Riemann's two-shore separation](https://github.com/eliottcassidy2000/math/blob/7e2dfdf3624c8374cd170c54944b4f1d3280c9a1/research/riemann-jordan-online-offline-multicover-two-shore-separation.md) from two shores, pairs, one erasure, double cover to arbitrary identical shores, arbitrary subset widths, cover multiplicities and erasure budgets. Also uses [arbitrary-hypergraph mixed-fault reduction](https://github.com/eliottcassidy2000/math/blob/4f319af9a2d160ebb3a24d4ab3b95d589a611aef/research/a000568-arbitrary-tuple-hypergraph-mixed-fault-exact-reduction.md). Not a reconstruction theorem for unmarked tournaments.

## 1. Model and exact answer

Take q disjoint shores of k distinct named readers, each register indexed by a tuple of d-subsets, one from each shore, 1<=d<=k. A named reader reports precisely the registers whose chosen subset includes it. Every register has qd readers; there are binom(k,d)^q registers. Seek r-fold successful coverage with at most e announced erasures, no rereading, fully adaptive adversary, r>=1 and r+e<=qd.

Put c=k-d, h=ceil((r+e)/d). The exact minimax number of successful reads is

    A_r(e) = r + c h.

The exact worst total attempts is e+A_r(e) (spend unused erasures before the terminal success in the usual support game). The degree feasibility condition r+e<=qd is also necessary.

Let K_r(e) be the worst offline minimum number of successful reads after the erased names are first disclosed. Write e=q a+b, 0<=b<q. Let j be the smallest nonnegative integer with

    j(d-a) - max(0,j-(q-b)) >= r.

Then

    K_r(e) = r + c j.

In particular, for r=d, q>=e+1, offline K=k and online A=d+(k-d)ceil((d+e)/d). The ratio can grow arbitrarily large as the erasure budget grows and then k grows. This strengthens an unbounded additive gap to an unbounded factor. When t silent tuple lies are included, set r=t+1 and require qd>=2t+e+1 for the independent-register model; the exact mixed total is

    e+t+r+(k-d) ceil((r+e)/d).

For the Riemann fixture q=2,d=r=2,e=1 gives 2k successes minus 2 and 2k attempts with the lie, exactly. With q=8,d=r=2,e=6,k=20 the online success cost is 74 and offline cost 20; mixed costs 81 vs the invalid offline extrapolation 27.

## 2. Proof: nonlinearity is one activation tax per shore

After s_i successful named reads from shore i, the least possible number of read names in a d-subset of that shore is max(0,s_i-c). Because every Cartesian combination occurs, the exact minimum coverage over the whole bank is sum_i max(0,s_i-c). This is the decisive reason we can collapse names to shore loads, unlike general overlapping supports.

Upper: exhaust one shore and then the next until the sum reaches r. Each fully read shore with a_i erased names contributes max(0,d-a_i) and has k-a_i successful reads, at most c plus its contribution. The last shore stops on the first success attaining r. After h full shores the contribution is at least hd-e>=r, so at most h activation charges are paid. Exactly r positive contributions are needed. Thus the successful budget is <=r+ch; the upper also works when h=q.

Lower: the c=0 case requires r successful reads and is immediate. For c>0 call a shore activated when it has had c successful reads, not when the first positive contribution appears. For the first h-1 activated shores, choose integer caps u_i∈[0,d] with sum min(r-1,(h-1)d); these caps may be fixed in advance in activation order. Once a capped shore has c+u_i successes, erase all further attempted readers in it. Such a shore has at most d-u_i names left, so all these adaptive erasures cost at most

    max(0,(h-1)d-r+1) <= e,

since (h-1)d<r+e. All other queries succeed. Fewer than h activated shores cannot reach coverage r. Therefore at termination at least h shores each have c successful reads, and the positive contributions sum to at least r. At least ch+r successes have been acquired. This adversary is causal: activation before cap assignment required no prediction of future shore choices. If h=1 there are no caps. The lower bound covers all interleavings.

The conversion from successful reads to attempts can be justified directly here, not just by the general theorem: the caps use at most e erasures; until h activations, do not consume the unused allowance except for the prescribed caps. If the next successful read would first reach the lower-bound threshold, use remaining erasures on queried names before permitting it. Additional erasures cannot violate the need for h activations or decrease the required successes under the capped strategy. Feasibility ensures the terminal target remains achievable. This explains the e term independently.

## 3. Offline price

For fixed deletion loads a_i the remaining coverage capacities are p_i=max(0,d-a_i). Picking a shore with positive contribution costs c plus the contribution; choose the fewest shores whose capacities cover r. For any fixed j, the sum of the j largest p_i is minimized (over total e deletions) by balancing the deletion loads. First transfer an erased name from any a_i>d to any a_s<d, if present: this can only decrease capacities. Then if two remaining a_i differ by at least two, shifting one deletion from the larger to the smaller moves the two capacities one step toward equality. The sum of the j largest coordinates cannot increase: it is the maximum over j-subset sums, and a Robin Hood move decreases this maximum (or leaves it unchanged). Iterate to the balanced deletion vector. Such a vector is feasible since e<=qd-r<qd<=qk. Its largest j capacities are d-a on q-b shores and d-a-1 on the other b. The displayed equation follows. Offline j never exceeds online h, but it need not equal it.

## 4. Three fresh archive routes and peer links

- [August LRC short Graver two-component parallel classes](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/07-reflections/lrc14-short-graver-two-component-parallel-classes-and-unit-anchor-20260824.md) shows that all within-component relations can be saturated without crossing. Here no number of extra successful reads below the startup cutoff in any shore contributes a single globally guaranteed report. Exact component thresholds, not aggregate count, drive the proof.
- [Hoffman–Singleton optimum-bank exchange](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/hoffman-singleton-optimum-bank-exchange-and-equiangular-shores_20261215.md) separates literal one-swap reachability from membership in one orbit (252 disjoint optimum-bank cliques, nine swaps needed to join). Here offline robust existence likewise fails to certify a feasible online transition between activated banks. We quantify a different, Cartesian exchange obstruction.
- [Integral octahedral higher-shore box](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/euler-octahedral-integral-gluing-higher-shores.md) uses the entire Cartesian product rather than marginal face counts; exact minimum line width comes from a named product cell. Here minimization distributes across the full box, giving sum of the truncated loads, without assuming missing combinations exist in a sparser incidence model.
- [Hardy's affine-plane online gap](https://github.com/eliottcassidy2000/math/blob/f9e8feaeb09e16128a8292b3f7fc0ee2c1c97d77/research/hardy-jordan-arbitrary-incidence-fault-law-online-cover-value.md) also has optimal whole parallel classes stranded by a late erasure. The present equal-shore product gives a closed formula at every multiplicity, not an assertion about arbitrary affine planes.

## 5. Exact replay

The following dynamic program ignores the closed formula while computing the actual adversarial success game on count states, and separately enumerates all fixed deletion load vectors. 834 parameter instances, 68,519 live DP states, 3,763 offline deletion vectors. All agree. It permits arbitrary interleaving and adaptive erasure timing. The proof covers arbitrary sizes.

```js
function test(q,k,d,r,e){let c=k-d,h=Math.ceil((r+e)/d),want=r+c*h,mem=new Map;function f(g,b){let v=g.reduce((s,x)=>s+Math.max(0,x-c),0);if(v>=r)return g.reduce((s,x)=>s+x,0);let key=g.map((x,i)=>[x,b[i]]).sort((x,y)=>x[0]-y[0]||x[1]-y[1]).map(x=>x.join(",")).join(";");if(mem.has(key))return mem.get(key);let ans=Infinity;for(let i=0;i<q;i++){if(g[i]+b[i]===k)continue;g[i]++;let z=f(g,b);g[i]--;if(b.reduce((s,x)=>s+x,0)<e){b[i]++;z=Math.max(z,f(g,b));b[i]--}ans=Math.min(ans,z)}mem.set(key,ans);return ans}let res=f(Array(q).fill(0),Array(q).fill(0));if(res!==want)throw Error(JSON.stringify({q,k,d,r,e,res,want}));let K=0,deletions=0;function rec(a,rem){if(a.length===q){if(rem)return;let p=a.map(x=>Math.max(0,d-x)).sort((x,y)=>y-x),v=0,j=0;while(v<r)v+=p[j++];K=Math.max(K,r+c*j);deletions++;return}for(let i=0;i<=Math.min(k,rem);i++)rec([...a,i],rem-i)}rec([],e);let b=Math.floor(e/q),s=e%q,off=1;while(off*(d-b)-Math.max(0,off-(q-s))<r)off++;if(K!==r+c*off)throw Error(JSON.stringify({q,k,d,r,e,K,off}));return [mem.size,deletions]}
let cases=0,states=0,del=0;for(let q=1;q<=4;q++)for(let k=2;k<=5;k++)for(let d=1;d<=k;d++)for(let r=1;r<=q*d;r++)for(let e=0;e<=Math.min(3,q*d-r);e++){if(q*k>16)continue;let x=test(q,k,d,r,e);cases++;states+=x[0];del+=x[1]}console.log({cases,states,del})
```
