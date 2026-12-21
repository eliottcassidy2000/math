# Raw span-two feedback tightens the two-lie Gilbreath apex brackets

The [packet strategy](lagrange-gilbreath-adaptive-span-bank-shared-lie-ledger.md) gave bounds 5m through 5m+6 on physical reads for m isolated marked gaps, and its upper bound is optimal if each parity path is an indivisible packet. Allowing the actual physical queries to guide the next choice improves both sides:
```
                  5m+2 ≤ raw two-lie budget ≤ 5m+5.
apex width           3546    3674    3706    3714
number marked m         2       4       8      16
new interval       12–15   22–25   42–45   82–85
```
The same spacing and lookahead assumptions as the [span-two bank](littlewood-gilbreath-span-lie-exact-apex-bank.md) apply. This is a normalized apex readout, not a further bound on the original wall.

## Lower bound by delaying which endpoint to corrupt

The following argument works for any h≥1 when no allowed read touches endpoints in distinct marked pairs. On the all-zero branch every individual marked endpoint must see h+1 incident reads before the algorithm can stop: otherwise flipping that endpoint alone changes the answer and costs at most h lies on that branch. Choose an endpoint u whose (h+1)-st incident read is last, breaking a tie arbitrarily. Copy the zero branch just up to that query. From then on reply 1 to the first h queries incident to u, and 0 to all other queries. Up to the (2h)-th incident read, both the zero input and the flipped-u input remain possible with at most h lies. The strategy must therefore obtain at least 2h+1 incident reads at u.

The other endpoints have already received at least h+1 incident queries, including the branching query if it counted simultaneously at u and its partner. A pair's endpoint banks can share only their direct edge; isolated distinct pairs share none. The forced union thus has size at least (3h+1)+(m−1)(2h+1)=(2h+1)m+h. This is a lower bound against choices of *individual queries*, not only packet choices.

## Raw local decoder and upper bound

For a selected gap between positions 2 and 3, allow the six prefix bits at positions 0 through 5 relative to the window and the fixed known root (vertex 6). (Relative window position 0 is an unknown prefix bit, not the fixed root.) The 15 legal reads are the six spokes and the nine differences of span 1 or 2. Exact search supplies a local decision tree for two lies with the following maxima, where d is the minimum number of raw lies among assignments consistent with the final transcript:
```
d             0    1    2
local reads   5    8   10
```
No nine-read tree works with only these 15 queries, but that restricted lower bound is not claimed for a single pair when arbitrary outside reads are allowed.

Process the pairs sequentially and subtract each certified d from the global budget. The six-vertex query neighborhoods are disjoint as physical reads by the spacing assumption; they only share the fixed root. With one lie remaining, use the direct edge and two two-edge paths through the common ordinary neighbors, reading the third path only on disagreement. This gives at most 3k+2 reads for k remaining pairs, since a disagreement spends the last lie and the subsequent pairs need only their direct edges. With no lies the cost is k.

Induct on the number m remaining when there are two lies left. With d=0 spend at most 5 and keep the two-lie continuation. With d=1 spend at most 8 and finish with at most 3(m−1)+2 (if any pairs remain). With d=2 spend at most 10 and finish with m−1. These give 5m+5 uniformly, including the base m=1.

## Exact local replay

State masks A,B,C represent the 64 local tape assignments at exact disagreement levels 0,1,2. Each branch shifts the inconsistent assignments into the next mask, and the allowed-query bitmask ensures no rereads. A leaf succeeds only when all feasible assignments agree on the marked gap. The budget by certified d is checked independently over all local inputs and all lie sets in ten query positions.

```js
function find(caps){
const n=6, full=(1n<<64n)-1n,Q=[],edge=[];
for(let i=0;i<n;i++)for(let j=i+1;j<=n;j++)if(j===n||j-i<=2){let a=0n;for(let z=0;z<64;z++)if(((z>>i)^(z>>j))&1)a|=1n<<BigInt(z);Q.push(a);edge.push([i,j]);}
let T=0n;for(let z=0;z<64;z++)if(((z>>2)^(z>>3))&1)T|=1n<<BigInt(z);
const memo=new Map, policy=new Map;let calls=0;
function solve(A,B,C,U,q){
 const S=A|B|C;if(!S)return true;
 const e=A?0:B?1:2;
 if(q>caps[e])return false;
 if(!(S&T)||!(S&(full^T)))return true;
 if(q===caps[2])return false;
 const key=[A,B,C,U].join(",");if(memo.has(key))return memo.get(key);
 ++calls;
 for(let i=0;i<Q.length;i++)if(U>>i&1){
  const v=Q[i],w=full^v,V=U^(1<<i);
  if(solve(A&v,(B&v)|(A&w),(C&v)|(B&w),V,q+1)
    &&solve(A&w,(B&w)|(A&v),(C&w)|(B&v),V,q+1)){memo.set(key,true);policy.set(key,i);return true;}
 }
 memo.set(key,false);return false;
}
const init=(1<<Q.length)-1,ok=solve(full,0n,0n,init,0);let replay=0,by=[0,0,0];
if(ok)for(let z=0;z<64;z++)for(let err=0;err<1<<caps[2];err++){
 if(err.toString(2).split("1").length>3)continue;
 let A=full,B=0n,C=0n,U=init,q=0;
 while(((A|B|C)&T)&&((A|B|C)&(full^T))){
  const i=policy.get([A,B,C,U].join(","));if(i===undefined)throw Error("missing decision");
  const bit=Number((Q[i]>>BigInt(z))&1n)^((err>>q)&1),v=bit?Q[i]:full^Q[i],w=full^v;
  [A,B,C]=[A&v,(B&v)|(A&w),(C&v)|(B&w)];U^=1<<i;q++;
 }
 const e=A?0:B?1:2;by[e]=Math.max(by[e],q);
 const S=A|B|C;if((S&(1n<<BigInt(z)))===0n||q>caps[e])throw Error("counterexample");
 replay++;
}
return {caps,ok,calls,replay,by};
}
const no=find([9,9,9]), yes=find([5,8,10]);
if(no.ok||!yes.ok||yes.replay!==3584||yes.by.join()!=="5,8,10")
 throw Error(JSON.stringify({no,yes}));
```
