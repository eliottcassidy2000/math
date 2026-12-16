# The 197-row crown test: 1,449 degree-marked profiles remain

This follows Euler's [two-coordinate 197 upper bound](https://github.com/eliottcassidy2000/math/blob/e4b3805525927ef04a32564db7436d5310f91188/research/gilbreath-thirteen-wheel-capacity-197-two-coordinate-shadow.md). Applying his pair and degree ledgers at 197 leaves 7,272 degree-marked profiles. The following extra test reduces them to **1,449** and excludes every profile with at most 91 low rows. The 166–197 actual capacity bracket is unchanged. This is a synthetic compiler, not a prime-row assertion.

For a named pair of coordinates, let S be the maximum available room in the 00 shadow inequality over its admissible intersections. A high row of weight w≥8 missing that pair adds at least
```
delta(w)=462w / C(11,w−1)−7
```
to the old B00 bound. Thus a possible high row of weight w must miss a clique of size 13−w in the graph of coordinate pairs with S≥delta(w). List all such prospective high rows, even if they cannot coexist. Within each fixed weight their immediate lower shadows must be disjoint: equality of one omitted-point subset would make the original rows differ in one coordinate on each side. If Q_w distinct shadow subsets occur in the union of the prospective rows, the number of actual weight-w rows is at most floor(Q_w/w). Therefore V−7y ≤ sum_{w=8}^{11}(w−7) floor(Q_w/w). Repeat on the complement, whose high excess is 6x−U. This charges the total weight surplus rather than relying on one very heavy row being present. Ignore interactions between different weights for this upper bound.

Replay by retaining the original definitions and replacing its final frontier driver with frontier(197), keeping the same two filters on x,y. Collect the good profiles emitted by sweep in raw. Then append:
```js

const CC=new Map, poss=(x,y,u,v)=>{let k=[x,y,...u,...v].join();if(!CC.has(k))CC.set(k,choices(x,y,u,v));return CC.get(k);};
function budget(x,y,rows){
 const slack=rows.map(([i,j],s)=>rows.map(([k,l],t)=>t===s?462:Math.max(-1,...poss(x,y,[i,j],[k,l]).map(([u,v])=>462-V5[6*x-5*(i+k)+4*u]-(7*y-6*(j+l)+5*v)))));
 let E=0;
 for(let w=8;w<=11;w++){
 const d=Math.round(C(11,w-1)), need=462*w-7*d,ss=new Set,mask=(1<<13)-1;
 const adj=slack.map(row=>row.reduce((a,v,t)=>v*d>=need?a|1<<t:a,0));
 function go(m,n,miss){if(n===0){const a=mask^miss;for(let t=a;t;t&=t-1)ss.add(a^(t&-t));return;}while(m){const b=m&-m,s=31-Math.clz32(b);m^=b;go(m&adj[s],n-1,miss|b);}}
 go(mask,13-w,0);E+=Math.floor(ss.size/w)*(w-7);
 }
 return E;
}
let keep=[],side={};
for(const z of raw){const [x,y,U,V,rows]=z;
 if((V===7*y||budget(x,y,rows)>=V-7*y)&&(U===6*x||budget(y,x,rows.map(([i,j])=>[y-j,x-i]))>=6*x-U)){keep.push(z);side[x]=(side[x]??0)+1;}
}
if(raw.length!==7272||keep.length!==1449||JSON.stringify(side)!==JSON.stringify({92:1,93:5,94:188,95:679,96:76,97:66,98:434}))throw Error("profile tally");
console.log(side);

```
