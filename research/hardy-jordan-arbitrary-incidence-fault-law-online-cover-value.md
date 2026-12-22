# Exact adaptive tuple recovery on arbitrary incidence: online cover value, not static deletion

2026-12-22. Extends [Euler's mixed-fault interval law](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) and Gauss's all-t interval extension (Slack 1797918080.797279). The genuinely new question is what happens when interval order is forgotten, for example a square matrix with reads along several directions.

## General theorem

Finite named reads are arbitrary subsets of the ordered or unordered registers. A successful read reports the entire tuple on that support, and each name can be attempted once. Up to t successful tuples may lie arbitrarily and up to e attempted names may be announced erased. Assume that the admissible set contains a common baseline and a different singleton-coordinate alternative for every register. Then recovery is feasible iff each register has at least 2t+e+1 readers. 

Define G_b(e) as the minimax number of SUCCESSFUL reads required to obtain b-cover in the following coverage-only game: choose an unused name, adversary may erase it (spend one erasure, cost zero) or return it (cost one, update coverage). Critically, the objective counts successes, not attempts, and the erasure budget is global. For any support system the exact worst number of attempts for full value recovery is

    e + G_(t+1)(e) + t.                    (1)

For interval systems G_b(e)=K_b(e), the worst minimum static b-cover after deleting up to e names, by the greedy exchange. For arbitrary supports G_b(e)>=K_b(e) and can be strictly larger. The game recurrence is exact with state (A,D,E) successful names, erased names, remaining erasures:

    g(A,D,E)=min_(i not in A union D) max(1+g(A+i,D,E), g(A,D+i,E-1)),

omitting the second branch if E=0; terminal zero is reached when A b-covers. A deficient state with no move has value infinity.

### Upper bound

Use an optimal coverage-only strategy for b=t+1; ignoring the tuple values gives at most G successful replies. Maintain the set of known corrupt physical names, discard their entire tuples, and let T be the initial t minus their count. Every register still has at least T+1 nondiscarded replies. If all agree they are true: false unanimity would exceed T remaining lies. Otherwise at a disputed register continue until some value is seen T+1 times. It must be true. There are enough surviving unused names: initially at least 2t+e+1, at most e erased and t-T discarded, leaving at least 2T+1 nondiscarded names. At least T+1 of these are truthful. 

Suppose this step identifies l newly corrupt names. At termination the disputed site has at least T+1 true reports, and its original number of nondiscarded reports was at least T+1. If the truth threshold already held, no new success was needed. Otherwise stopping on its first attainment gives exactly T+1 true reports, so the extra successes are at most l. Discard all l names and repeat with T-l. Total extra successes at most t and total erasures at most e (INCLUDING those which occur during this repair phase). This proves (1)'s upper bound.

### Lower bound

On baseline answers simulate an adversary of the coverage-only game that forces at least G successes before (t+1)-cover. The decoder cannot stop before that cover: a register read at most t times can be changed alone with the old transcript explained by <=t lies. Intercept the first successful move which would complete the virtual cover. Just before it there are at least G-1 successes, and some register has at most t previous successes. Instead of completing the virtual move, first spend every remaining erasure. Then on the next t successful replies, use the singleton-alternative value at that one register whenever it occurs, baseline values elsewhere. The transcript is consistent with the baseline (at most t new lies), and with the singleton alternative (at most t previous lies), irrespective of which supports are actually chosen. At least one further success is forced; total at least e+G+t attempts. This also works at t=0 with an empty alternate stage. If a register has <=2t+e readers, erase up to e and split the remaining readers between two indistinguishable singleton inputs, at most t lies per world. This proves the feasibility condition. The lower bound permits arbitrary data-dependent choices.

## Strict gap: the four-direction square of order three

Use nine registers indexed by F_3^2, twelve named line reads in four parallel classes (horizontal, vertical, slopes +1,-1), t=e=1. Every register has exactly four readers. K_2(1)=6: two unaffected complete parallel classes double-cover and every read contains three sites. But the exact online value G_2(1)=8, hence optimal adaptive attempts =10 rather than 8.

The obstruction to static optimality has a closed geometric explanation. In any affine plane of order q with a set of parallel directions, an exact b-cover by bq lines uses exactly b complete parallel classes. For each direction, summing the point cover over a line L gives q times its own selection bit plus the total selected lines in the other directions, independent of L. So every line in that class has the same bit.

More generally choose q+1>=2t+2, use any 2t+2 directions, e=1 and b=t+1. Static K_b(1)=bq. An online adversary waits. If a second read in a previously successful direction is attempted before the first b+1 distinct directions succeed, erase it; its earlier successful line can no longer belong to a complete class. Otherwise allow the first b+1 distinct directions to succeed, then erase the next attempt. These cannot all belong to just b complete classes. Therefore every resulting cover requires more than bq successes; in the latter case it cannot already have stopped, since b+1<bq (q>=3 here). Thus G_b(1)>=bq+1. The order-three box has the stronger exact bq+2 via finite game recurrence. An upper bound bq+q-1 follows by completing classes serially, losing at most q-1 already successful lines from the single disrupted class.

It is specifically the cross-direction incidence, not the shape of an individual read, which destroys the static formula. A tournament tiling can store the nine registers as a 3x3 marked binary matrix; the fault model reads named lines of that matrix, not all arcs or an isomorphism-invariant tournament observable.

## Verification

Exact coverage recursion computes K=6, G=8 on the twelve masks below. Independent full transcript minimax (binary registers, arbitrary returned tuples) verifies equation (1) on 479 feasible seeded families, t,e=0..2, n=2,3. Separate random interval replay checked Gauss's formula for t=1..3 and e=0,1 on 408 feasible line banks. No assumption of random data is used in either theorem; finite checks are independent of the proofs.

Three archive transfers:
* [Moore57 conditional 343-site residue and marked affine subplane](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/moore57-343-residue-third-coclique-affine-subplane.md) forces eight parallel classes in the equality face. Our affine-plane equation uses those orthogonal classes as named read directions; the original graph existence is still open.
* [June LRC THM-390 singleton-carrier cover](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/01-canon/theorems/THM-390-lrc-padic-zero-branch-cover-core.md) distinguishes a forced cover from a single witness. It suggests separating the static quota from the adaptive cost of reaching the quota.
* [October Collatz parameter-complement guards](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/collatz_parameter_cover_20261007e.md) preserves actual read/action names when routes reach a common future; the repair invariant here likewise discards a particular physical tuple, not every report bearing the same value or support.

This is a tuple access theorem. It neither computes unmarked A000568 nor gives actual prime adjacency.

```js
let seed=1729;function rng(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n}const pop=x=>{let s=0;while(x){x&=x-1;s++}return s};
function cover(n,Q,m,d){const N=1<<Q.length;let K=0;for(let D=0;D<N;D++){if(pop(D)>d)continue;let best=Q.length+1;for(let B=0;B<N;B++){if(B&D||pop(B)>=best)continue;let ok=true;for(let j=0;j<n;j++){let c=0;for(let k=0;k<Q.length;k++)if((B>>k&1)&&(Q[k]>>j&1))c++;if(c<m){ok=false;break}}if(ok)best=pop(B)}K=Math.max(K,best)}return K}
function minimax(n,Q,t,e){let total=1<<n,N=1<<Q.length,memo=new Map(),cap=t+1;function rec(U,E,c){let alive=c.filter(v=>v<cap).length;if(alive<=1)return 0;if(!U)return 99;let key=U+'|'+E+'|'+c.join('');if(memo.has(key))return memo.get(key);let best=99;for(let i=0;i<Q.length;i++)if(U>>i&1){let V=U^(1<<i),s=Q[i],worst=0;if(E)worst=rec(V,E-1,c);if(worst+1>=best)continue;for(let v=s;;v=(v-1)&s){let z=c.map((h,x)=>Math.min(cap,h+Number((x&s)!==v)));if(z.some(h=>h<cap))worst=Math.max(worst,rec(V,E,z));if(worst+1>=best||v===0)break}best=Math.min(best,worst+1)}memo.set(key,best);return best}return rec(N-1,e,Array(total).fill(0))}
function values(n,Q,b,e){let U=(1<<Q.length)-1,ok=new Uint8Array(U+1);for(let s=0;s<=U;s++){let f=true;for(let i=0;i<n;i++){let c=0;for(let j=0;j<Q.length;j++)if((s>>j&1)&&(Q[j]>>i&1))c++;if(c<b){f=false;break}}ok[s]=f}
let K=0;for(let d=0;d<=U;d++)if(pop(d)<=e){let k=99;for(let s=U^d;;s=(s-1)&(U^d)){if(ok[s])k=Math.min(k,pop(s));if(!s)break}K=Math.max(K,k)}
let memo=new Map();function f(a,d,E){if(ok[a])return 0;let k=a+'|'+d+'|'+E;if(memo.has(k))return memo.get(k);let best=99;for(let i=0;i<Q.length;i++)if(!((a|d)>>i&1)){let v=1<<i,good=f(a|v,d,E),bad=E?f(a,d|v,E-1):0;best=Math.min(best,Math.max(1+good,bad))}memo.set(k,best);return best}
return [K,f(0,0,e)]}
let counts={};for(let t of [0,1,2])for(let e of [0,1,2]){let c=0;for(let k=0;k<70;k++){let n=2+rng(2),q=2*t+e+1+rng(3),Q=[];for(let i=0;i<q;i++)Q.push(rng(4)?(1<<n)-1:1+rng((1<<n)-1));if(Array.from({length:n},(_,j)=>Q.filter(s=>s>>j&1).length).some(x=>x<2*t+e+1))continue;let [K,G]=values(n,Q,t+1,e),want=G+t+e,got=minimax(n,Q,t,e);if(want!==got)throw Error(JSON.stringify({n,Q,t,e,K,G,want,got}));c++}counts[t+','+e]=c}text(counts);
let Q=[73,146,292,273,98,140,161,266,84,7,56,448];
let kg=values(9,Q,2,1);
if(kg.join(',')!=='6,8')throw Error(kg);
text({affinePlane:kg});
```
