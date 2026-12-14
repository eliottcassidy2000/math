# Exact small-support ceilings sharpen the touched-center shadow ledger

This extends [Littlewood's marked-center shadow ledger](https://github.com/eliottcassidy2000/math/blob/0f94fffa5d58891563c9cf4107938b8e9dcd3360/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md). At maximum degree nine and order at least 40, let I be the set of free neighbors of a degree-nine center, B the size of their combined exterior neighborhood, and q the number of other full-degree link vertices with a free crossing edge outside that shadow. A safe ten-set is guaranteed in four additional ranges:

| Free neighbors | q at most | Previous B at most | New B at most |
|---:|---:|---:|---:|
| 1 | 0 | 2 | 3 |
| 1 | 5 | none | 0 |
| 2 | 5 | 3 | 4 |
| 2 | 7 | 2 | 3 |

These are sufficient conditions, not sharpness claims for real hosts, and not full Erdős #151.

The support graph on simple parents has no triangle, since each support forces an actual free mate–mate edge. It has no K_(2,3) by the [exclusive wedge marks](https://github.com/eliottcassidy2000/math/blob/a6a61e61ebff60381fecf95a7b7e45f2dd28b7a7/research/erdos151_degree_nine_no_touch_uncapped_20261214.md). This is unchanged by keeping I in all exchanges, because selected exterior sites avoid I and I has no link edges. Thus use both the wedge degree moment and the exact extremal ceiling for triangle-free K_(2,3)-free support. On w=0,…,9 vertices the ceilings are 0, 0, 1, 2, 4, 5, 7, 9, 12, 14. The elementary codegree inequality alone already adds the two q=5 entries; the exact ceilings add the other two.

For the graph search, relabel a maximum-degree vertex as 0 and its k neighbors as 1,…,k. They induce no edge. Try each feasible k and enumerate remaining edges in order. When adding ij, reject a triangle (common neighbor of i,j) or any resulting codegree at least three. It suffices to inspect pairs (x,j) with x a current neighbor of i and pairs (x,i) with x a current neighbor of j: only those codegrees can increase. Degree and remaining-edge counts are upper bounds because adding edges cannot make a forbidden edge legal. The replay finds a witness at each ceiling and rejects the next edge count. Subgraph monotonicity excludes every larger count. The existing contact ledger runs unchanged except for substituting the exact ceiling for Mantel's and keeping the common-neighbor moment.

Archive draws: [Paley pair designs](https://github.com/eliottcassidy2000/math/blob/b771cb742b197f05b2eac3746709773a59bde634/01-canon/theorems/THM-309-five-cycle-design-paley.md) for the common-neighbor count, [Macaulay flag separation](https://github.com/eliottcassidy2000/math/blob/6d8295afff4f76cdb9c636c52aac1a5750d98a78/01-canon/theorems/THM-2942-macaulay-extraneous-flag-factor-and-pluecker-mutation.md) for the independent graph ceiling, and [named Chan–Pak endpoint transfer](https://github.com/eliottcassidy2000/math/blob/9f5bdfaea3a2debeaac8d076c0367d5006aca71a/05-knowledge/results/zero_ready_strong_switch_20261103/INCOMING.md) for retaining the actual shadow before the local test.

```js

function has(n,M){
 const pc=Array.from({length:1<<n},(_,x)=>x?1+0:0);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
 let count=0, witness;
 for(let k=Math.ceil(2*M/n);k<n;k++){
  let A=Array(n).fill(0);for(let i=1;i<=k;i++){A[0]|=1<<i;A[i]|=1;}
  let E=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(i>k||j>k)E.push([i,j]);
  function can(i,j){
    if((A[i]&A[j])||pc[A[i]]>=k||pc[A[j]]>=k)return false;
    for(let x=A[i];x;x&=x-1){let y=31-Math.clz32(x&-x);if(pc[A[y]&A[j]]>=2)return false;}
    for(let x=A[j];x;x&=x-1){let y=31-Math.clz32(x&-x);if(pc[A[y]&A[i]]>=2)return false;}
    return true;
  }
  function rec(edge,es){
   count++;if(edge>=M){witness=A.slice();return true;}
   let live=0,slots=0;for(let i=1;i<n;i++)slots+=k-pc[A[i]];
   if(edge+(slots>>1)<M)return false;
   for(let z=es;z<E.length;z++){let [i,j]=E[z];if(can(i,j))live++;}
   if(live+edge<M)return false;
   while(es<E.length){let [i,j]=E[es++];if(!can(i,j))continue;
    A[i]^=1<<j;A[j]^=1<<i;if(rec(edge+1,es))return true;A[i]^=1<<j;A[j]^=1<<i;
    if(--live+edge<M)return false;
   }return false;
  }
  if(rec(k,0))return [true,count,witness];
 }return [false,count];
}

const ceiling=[0,0,1,2,4,5,7,9,12,14];
for(let n=2;n<=9;n++)if(!has(n,ceiling[n])[0]||has(n,ceiling[n]+1)[0])throw Error("ceiling "+n);
function gate(d,m,u,q){
 const e=m%2,s=m*(d-2)-e-2*u;let bad=[];
 for(let x=0;x<=m;x++)for(let y=-q;y<=s;y++){
   const w=m-x,D=w+y;if(D<0)continue;
   if(x>y&&(d-3)*x-(d-4)*y>3*s+2*e+(d-1)*q)continue;
   const F=Math.max(0,u-m+x-s+y-Math.min(x*(x-1)/2,Math.floor((x+e)/2))-(d-3)*Math.min(x,y+q)-q);
   if(F>w*(w-1)/2)continue;
   if(w===0){bad.push([x,y,F]);continue;}
   let a=Math.floor(2*F/w), b=2*F-a*w;
   if((w-b)*a*(a+1)+b*(a+1)*(a+2)>2*w*(d-1))continue;
   if(F>ceiling[w])continue;
   if((w-b)*a*(a-1)/2+b*a*(a+1)/2>2*(w*(w-1)/2-F))continue;
   bad.push([x,y,F]);
 }return bad;
}
const table=[];
for(let r=1;r<=9;r++){
 const m=9-r;if(m===1)continue;
 table.push(Array.from({length:m+1},(_,q)=>{
   let b=-1;for(let B=0;B<=30;B++)if(!gate(9,m,30-B,q).length)b=B;
   return b;
 }));
}

const expected=[[3,2,1,1,0,0,-1,-1,-1],[6,6,5,5,4,4,3,3],[9,9,8,8,7,7,6],[13,13,12,12,11,10],[16,16,15,15,14],[20,19,19,18],[23,22,22],[29]];
if(JSON.stringify(table)!==JSON.stringify(expected))throw Error(JSON.stringify(table));
console.log(table);
```
