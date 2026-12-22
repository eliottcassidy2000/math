# One matched link between cube fragments improves the connected erasure guarantee

[Euler's simultaneous cube-fragment profile](https://github.com/eliottcassidy2000/math/blob/c56bc51614b907a28767fd9b0927ec09224a9ed3/research/euler-gilbreath-planar-cubic-sharp-erasure-gap.md) gives 3m/2 guaranteed pairs at e=7m/2 if the links in the [planar cubic replacement](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/gilbreath-regular-bipartite-online-erasure-gap.md) are omitted. Retaining just a **perfect matching of skeleton links** raises that lower bound to **ceil(5m/3)**. The full connected guarantee is now between ceil(5m/3) and 2m; the latter is the original adversary bound. This is the legal-pair observer game, not a prime-cube assertion.

## The 14-site block

A matched link joins two copies of Q3 minus a vertex at named ports. Any pair of ports gives the same block up to an automorphism of the two fragments. Its exact adaptive pair-success profile for local erasures 0 through 19 is
```
7,6,6,5,5,4,4,4,3,3,3,2,2,2,2,1,1,1,1,0.
```
There is one adaptive policy attaining all entries without knowing the local erasure budget. The recurrence below separately checks the fixed-budget optimum and this stronger, simultaneous realizability. The respective cumulative costs of denying 1 through 7 pairs are 1,3,5,8,11,15,19, so the marginal prices are **1,2,2,3,3,4,4**.

## Add only matched links, then combine exact local profiles

The skeleton is regular bipartite, so it has a perfect matching. Keep the links on that matching and ignore every other external link. There are g=m/2 disjoint 14-site blocks. The common local policy ensures the observer gets at least the sum of the profiles for whatever allocation was used. Conversely an adversary can assign hard budget portions to the blocks in advance and use each local upper-bound strategy independently, even if the queries are interleaved. Hence the exact worst guarantee in this restricted query graph is obtained by buying the cheapest marginal losses from the displayed prices. Their order is nondecreasing within each block, so the global cheapest list is always feasible.

At e=7g, the adversary buys all g first losses for g, all 2g losses priced at two for 4g, and floor(2g/3) losses priced at three. From the 7g intact pairs this leaves 4g−floor(2g/3)=ceil(10g/3)=ceil(5m/3). The average e per block is seven, but doing a fixed-seven computation block by block would overestimate the guarantee: mixing local budgets five and eight exposes the true aggregate price.

## Exact replay

For the local recurrence a successful probe removes every remaining edge meeting the two endpoints; an erasure removes only the probed edge. The simultaneous check stores the remaining target vector: success subtracts one from each target entry, and erasure shifts the vector left. This does not treat the erasure budget in a specific block as observable.

```js
const output=(()=>{const E=[];for(let g=0;g<2;g++)for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if([1,2,4].includes(a^b))E.push((1<<(7*g+a-1))|(1<<(7*g+b-1)));E.push(1|(1<<7));
const full=(1<<E.length)-1,X=E.map(w=>E.reduce((s,v,j)=>s|(v&w?1<<j:0),0)),M=new Map,C=new Map;
function f(A,e){if(!A)return 0;const key=A*32+e;if(M.has(key))return M.get(key);let ans=0;
for(let x=A;x;x&=x-1){let h=x&-x,j=31-Math.clz32(h);let y=1+f(A&~X[j],e);if(y<=ans)continue;if(e)y=Math.min(y,f(A^h,e-1));if(y>ans)ans=y;}
M.set(key,ans);return ans;}
function simultaneous(A,target){while(target.length&&target.at(-1)<=0)target=target.slice(0,-1);if(!target.length)return true;if(!A||target.some((h,e)=>h>f(A,e)))return false;
let key=A+":"+target.join();if(C.has(key))return C.get(key);let ok=false;
for(let x=A;x;x&=x-1){let h=x&-x,j=31-Math.clz32(h);if(simultaneous(A&~X[j],target.map(t=>t-1))&&simultaneous(A^h,target.slice(1))){ok=true;C.set(key,j+1);return true;}}
C.set(key,0);return false;}
const prof=Array.from({length:E.length+1},(_,e)=>f(full,e));

if(prof.join()!=="7,6,6,5,5,4,4,4,3,3,3,2,2,2,2,1,1,1,1,0"||!simultaneous(full,prof))throw Error(JSON.stringify(prof));
return {prof,states:[M.size,C.size]};})();
console.log(output);
```

Archive transfers: [the two-tiling reference flag](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) suggests retaining an actual named link instead of combining all interfaces; [the level-11 Tate-line transition](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) suggests testing whether the individually optimal choices lift to one coherent policy; [the fixed-moment Pollock obstruction](https://github.com/eliottcassidy2000/math/commit/60ff89e4b6d229a8abefbcb7fe120da061275f64) suggests distinguishing a common average from a common fiber, here the difference between a fixed spend of seven everywhere and the worst mixed allocation.
