# The 5/7/10 raw-read profile is componentwise optimal; its first reads are exactly seven

For the [six-endpoint span-two bank](https://github.com/eliottcassidy2000/math/blob/9ade404b41e9eeb837f8db0a06dc0f8b951eef91/research/erdos-gilbreath-raw-span-two-lies-tightened-bounds.md), number the unknown endpoints 0 through 5 and ground 6. Read edges of span at most 2 plus every spoke to ground, without repeats. The target is the xor of endpoints 2 and 3, under as many as two wrong reads. The [previous certified-lie profile](https://github.com/eliottcassidy2000/abstract-structures/blob/99625d1effea4d6a8c14f3ccc29e8a4672be3279/abstract-concepts/gilbreath-span-two-certified-lie-profile-sharp.md) proves lexicographic optimality of 5/7/10. Here it is **componentwise** optimal: even allowing all fifteen reads on both the honest branch and the two-certified-lie branch, the cap of six at exactly one certified lie is impossible. Also, exactly **seven** first queries can start a tree attaining all three caps.

## The honest-bank cut fixes the possible first reads

On an honest transcript, the observed cut from flipping either single target endpoint must have at least three reads, or the flipped assignment remains compatible with two lies. Therefore an honest five-read bank must include the direct target edge and use exactly two more incident edges per target. No selected edge can avoid both targets. If a non-ground neighbor in this bank is connected by just one selected edge to a terminal, the cut containing that terminal **and** its private neighbor crosses only two reads (rather than three): one edge has become internal, and there are no other selected incident edges at the neighbor. So every used non-ground neighbor is shared. The only two ordinary common neighbors of targets 2 and 3 are 1 and 4; ground 6 gives another two-edge alternative. Consequently every five-read honest bank is the direct edge plus **two of the three** two-edge alternatives through 1,4,6. Conversely these are honest certificates since any target-changing assignment differs on at least one edge of every one of the three disjoint paths.

Every first query occurs on an honest transcript, so its membership in the union of those three honest banks is necessary. The seven possibilities are (2,3), (1,2), (1,3), (2,4), (3,4), (2,6), (3,6). They all work: the exact branch replay with each first query forced constructs a full 5/7/10-cap tree and tests all 3,584 input/error masks per tree. The unforced cap triple (15,6,15) fails in 39,810 nonterminal memo states. The honest cut gives the coordinatewise lower bound of five on the first cap, and the [nine-read impossibility](https://github.com/eliottcassidy2000/math/blob/9ade404b41e9eeb837f8db0a06dc0f8b951eef91/research/erdos-gilbreath-raw-span-two-lies-tightened-bounds.md) gives the last cap lower once the middle is at most seven. More directly, (15,15,9) with all caps truncated to 9 is not the right test for the last cap alone: the assertions below explicitly check (15,15,9) separately with a maximum-depth guard independent of the last cap.

The minimum remaining disagreement number d is a lower certificate, not the actual hidden expenditure. At a node already exceeding its cap[d], an assignment attaining d can answer truthfully forever, so that branch cannot be repaired by forcing d to rise. Query restrictions, local endpoints, and no-reread assumption are part of the theorem. In particular this does not establish a stronger unrestricted multi-pair strategy or a new prime-2 wall.

Archive comparisons: the [Fano incidence notebook](https://github.com/eliottcassidy2000/math/blob/43a4a6c876e0687d570125c7302d87beda08dcdb/agents/broadcast/MSG-231-from-kind-pasteur-2026-03-14-kind-pasteur-2026-03-14-s100.md) motivates testing which first incidence can start a certificate. The [one-lie path fan](https://github.com/eliottcassidy2000/math/blob/1822d4e0ef9ab3d3eb24479e9ea7ea2b72990f01/research/weil-gilbreath-apex-fixed-one-lie-path-fan.md) uses the same cut obstruction with endpoint spokes and a shorter span, and the [oriented Prym cubic sign](https://github.com/eliottcassidy2000/math/blob/ee7edad6ee5363d472efdc9eb4860d60a2ccc4b5/research/weil-riesel-prym-oriented-slope-sign-and-seam-density.md) is a separate instance where keeping named data resolves ambiguity left by an aggregate. 

```js

function find(caps,first=-1){
const n=6, full=(1n<<64n)-1n,Q=[],edge=[];
for(let i=0;i<n;i++)for(let j=i+1;j<=n;j++)if(j===n||j-i<=2){let a=0n;for(let z=0;z<64;z++)if(((z>>i)^(z>>j))&1)a|=1n<<BigInt(z);Q.push(a);edge.push([i,j]);}
let T=0n;for(let z=0;z<64;z++)if(((z>>2)^(z>>3))&1)T|=1n<<BigInt(z);
const memo=new Map, policy=new Map;let calls=0;
function solve(A,B,C,U,q){
 const S=A|B|C;if(!S)return true;
 const e=A?0:B?1:2;
 if(q>caps[e])return false;
 if(!(S&T)||!(S&(full^T)))return true;
 if(q===Math.max(...caps))return false;
 const key=[A,B,C,U].join(",");if(memo.has(key))return memo.get(key);
 ++calls;
 for(let i=0;i<Q.length;i++)if(U>>i&1 && (q || first<0 || i===first)){
  const v=Q[i],w=full^v,V=U^(1<<i);
  if(solve(A&v,(B&v)|(A&w),(C&v)|(B&w),V,q+1)
    &&solve(A&w,(B&w)|(A&v),(C&w)|(B&v),V,q+1)){memo.set(key,true);policy.set(key,i);return true;}
 }
 memo.set(key,false);return false;
}
const init=(1<<Q.length)-1,ok=solve(full,0n,0n,init,0);let replay=0,by=[0,0,0];
if(ok)for(let z=0;z<64;z++)for(let err=0;err<1<<Math.max(...caps);err++){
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
return {caps,ok,calls,replay,by,firstEdge:edge[first]};
}

const mid=find([15,6,15]);
const last=find([15,15,9]);
if(mid.ok||last.ok)throw Error("cap lower");
const good=new Set(["2,3","1,2","1,3","2,4","3,4","2,6","3,6"]);
for(let i=0;i<15;i++){
 const r=find([5,7,10],i);
 if(r.ok!==good.has(r.firstEdge.join())||r.ok&&(r.replay!==3584||r.by.join()!=="5,7,10"))throw Error(JSON.stringify(r));
}
```
