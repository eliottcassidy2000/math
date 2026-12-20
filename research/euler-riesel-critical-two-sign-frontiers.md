# Both signs on a critical wheel: exact arbitrary-phase frontiers

Count phases of the two sequences k·2^n−1 and k·2^n+1 hit by the same set of prime guards with a common coefficient k. The odd-order guard is allowed on the minus sheet only. Independent CRT assignment realizes every minus-phase placement in this model. This is not the same-sign robustness objective (one guard erased), nor the both-sign model disallowing primes of odd order.

| Period | Pareto points | Minimum total holes | Best balanced covered count on each sheet (minimum of the two) |
|---:|---:|---:|---:|
| 24 | 8 | 8 | 19 |
| 80 | 21 | 21 | 68 |
| 112 | 34 | 34 | 94 |

At 112 the total-hole minimum is attained at (94,94), among other pairs. At 80, (69,68) and (68,69) attain 21 holes. At 24, (21,19) is *not* feasible; the minimizing frontier pairs are (19,21) and (18,22). (Pairs are minus coverage, plus coverage.)

## Why the two remaining masks suffice

The order-two guard fixes one complete minus parity and the other complete plus parity. Translate the phases to normalize these, then read only the two complementary half-row masks. Each higher dyadic guard of order 2^i keeps its parity under sign change, so it can affect only one of those two masks. On that mask it contributes an arbitrary depth i−1 coset of the half-row variable. Exactly the same applies to a mixed guard with b≥2, where its order is 2^b q, except that it affects just one column. The odd-order mixed guard contributes a whole minus half-column. An order-2q guard covers both half-columns if its minus phase uses the uncovered minus parity; otherwise it affects neither. The latter option is dominated and can be omitted for a Pareto frontier.

For each dyadic type and each subset of mixed guards, keep both union masks inside one column. A last DP partitions the guards among interchangeable columns, pads with empty columns, and takes the best plus coverage for each attainable minus count. This gives the exact entire Pareto frontiers, not just upper bounds. Direct raw enumeration of the 55,296 placements agrees at period 24. Requiring full minus coverage recovers the [previous exact endpoint law](./euler-critical-riesel-full-minus-opposite-sheet.md); allowing holes on the minus side strictly improves the sum at all three periods.

```js
function signed(a,q,b){
let R=1<<(a-1), norm=1<<q, masks=Array.from({length:a},(_,d)=>Array.from({length:1<<d},(_,r)=>Array.from({length:R},(_,x)=>x).reduce((s,x)=>s|((x%(1<<d)===r)?1<<x:0),0))),pc=Array.from({length:1<<R},(_,x)=>x.toString(2).replace(/0/g,"").length),full=(1<<R)-1;
let types=new Set;function dfs(i,u,v){if(i===a){types.add(u+(v<<R));return;} for(let m of masks[i]){dfs(i+1,u|m,v);dfs(i+1,u,v|m);}}dfs(1,0,0);
let best=new Int16Array(R*q+1).fill(-1);
for(let z of types){let u=z&full,v=z>>R,h=pc[u],k=pc[v],C=[[[0,0]]],memo=[new Set([z])];
for(let s=1;s<norm;s++){let bit=s&-s,i=31-Math.clz32(bit),t=new Set();for(let w of memo[s^bit]){let x=w&full,y=w>>R;if(!b[i])t.add(full+(y<<R));else if(b[i]===1)t.add(full+(full<<R));else for(let m of masks[b[i]-1]){t.add((x|m)+(y<<R));t.add(x+((y|m)<<R));}}memo[s]=t;let ret=new Int16Array(R+1).fill(-1);for(let w of t){let x=pc[w&full]-h,y=pc[w>>R]-k;ret[x]=Math.max(ret[x],y);}C[s]=Array.from(ret.entries()).filter(x=>x[1]>=0);}
let F=[[[0,0]]];for(let s=1;s<norm;s++){let bit=s&-s,M=new Int16Array(R*q+1).fill(-1);for(let sub=s;sub;sub=(sub-1)&s)if(sub&bit)for(let [x,y] of C[sub])for(let [X,Y] of F[s^sub])M[x+X]=Math.max(M[x+X],y+Y);F[s]=Array.from(M.entries()).filter(x=>x[1]>=0);}for(let [x,y] of F[norm-1])best[x+q*h]=Math.max(best[x+q*h],y+q*k);
}
let mx=-1,out=[];for(let i=best.length-1;i>=0;i--)if(best[i]>mx){mx=best[i];out.push([R*q+i,R*q+mx]);}return {types:types.size,out,holes:Math.min(...out.map(([x,y])=>4*R*q-x-y))};
}
for(const c of [[3,3,[0,2,3]],[4,5,[0,1,2,3,4]],[4,7,[0,1,2,2,3,4,4]]])
 console.log(signed(...c));
```
