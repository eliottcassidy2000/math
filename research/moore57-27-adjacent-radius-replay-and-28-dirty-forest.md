# The adjacent wing charts at 27 and the first outer constraints at 28

**Conditional.** This independently replays the two-hole branch of the [27-core exclusion](https://github.com/eliottcassidy2000/math/blob/e41a5be158a084934c2071361b6c2becbb1b951b/research/moore57-397-coclique-excludes-all-27-cell-negative-cores.md) using two adjacent wing centers rather than all four. It then gives analytical cuts on the 28-cell core. Neither the 397-coclique nor the Moore graph has been excluded.

## Two adjacent radius-two charts at 27

Use the [contact bounds](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md) and the [two-hole wing lemma](https://github.com/eliottcassidy2000/math/blob/191405d752714b3d2979f465ca832869ca12a2cf/research/moore57-397-coclique-27-two-hole-wing-forest.md). The degree of each rectangle cell is four: it lies on two clean lines of five core cells each and therefore has at most 18 allowable destinations within two steps, whereas five neighbors would give at least 20. Each wing has degree five.

Take adjacent wings x,y. Their other neighbors A,B are disjoint. There are no edges inside either bank or between them (triangles and squares). For a path take its two middle wings, so A and B each comprise one end wing and three rectangle cells. The radius counts, not including their centers, are 22 at both x and y; these are all destinations differing on both coordinates. Of these, nine are already supplied by y and A∪B for the x chart. Every remaining eligible site takes one parent in A; the same applies independently to B. Individual parent capacities are precisely their degrees minus one.

For a matching take one of the two edges. The banks now each have four rectangle cells; those twelve child slots per bank omit either zero or one eligible site, since each wing has at least four same-line cells. Try each possible omission. The second wing edge is kept throughout. The residual vertices must supplement their fixed degrees by picking neighbors on pairwise distinct rows and columns; any two picked neighbors already sharing a neighbor cannot be picked together. The verifier tests this condition at each residual vertex separately, not a simultaneous edge assignment.

Normalize the two holes to (0,0),(0,1) or (0,0),(1,1), transposing the aligned case if necessary. The two dirty coordinates along each axis either coincide or differ; the code keeps both choices where legal. Path orders modulo reversal are precisely the eight written below, and matching orders are the two written below. The counts use these named normalizations and are not counts up to isomorphism: **4,344 path bank choices and no joint pair of saturated charts; 2,160 matching bank choices and 8,820 joint partial charts, none passing the residual local degree veto**. This is a different cut from [Gauss's four-center check](https://github.com/eliottcassidy2000/math/blob/f4c512004e18874f07c4a5699031954a9d2483bb/research/gauss-moore57-core27-two-hole-four-wing-ball-veto.md).

```js
function pathSolve(aligned,shareR,shareC,ord){
 const V=[[0,5],[aligned?0:1,shareR?5:6],[5,0],[shareC?5:6,1]];
 if(V[0]+""===V[1]+"")return null;
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)
 if(!(i===0&&j===0)&&!(i===(aligned?0:1)&&j===1))V.push([i,j]);
 const w=27, diff=(i,j)=>V[i][0]!==V[j][0]&&V[i][1]!==V[j][1], N=Array(w).fill(0), dx=V.map((_,i)=>V.reduce((a,_,j)=>diff(i,j)?a|1<<j:a,0));
 function add(i,j){
   const a=N[i],b=N[j],I=1<<i,J=1<<j;
   if(!(dx[i]&J)||a&J||a&b||(a&~dx[j])||(b&~dx[i]))return false;
   for(let e=a;e;e&=e-1){const k=31-Math.clz32(e&-e);if(N[k]&b)return false;}
   N[i]|=J;N[j]|=I;return true;
 }
 function rem(i,j){N[i]^=1<<j;N[j]^=1<<i;}
 for(let i=0;i<3;i++)if(!add(ord[i],ord[i+1]))return null;
 const [u,x,y,v]=ord;
 const diffX=V.reduce((s,_,i)=>s+(+diff(x,i)),0),diffY=V.reduce((s,_,i)=>s+(+diff(y,i)),0);
 if(diffX!==22||diffY!==22)return null;
 const A=[u], B=[v], P=[];let banks=0, assignments=0,starPass=0,poss=null,nodes=0;
 function fin(){
   assignments++;
   const small=P.map(i=>P.filter(j=>{if(add(i,j)){rem(i,j);return true;}return false;}));
   for(let k=0;k<P.length;k++){
      const i=P[k], q=4-pop(N[i]);let yes=false;
      function tr(list,k){
        if(list.length===q){yes=true;return;}
        for(let t=k;t<small[P.indexOf(i)].length&&!yes;t++){const j=small[P.indexOf(i)][t];if(list.every(l=>diff(l,j)&&!(N[l]&N[j])))tr([...list,j],t+1);}
      }
      tr([],0);if(!yes)return;
   }
   starPass++;if(!poss)poss=N.slice();
 }
 function pop(z){let q=0;for(;z;z&=z-1)q++;return q;}
 function cover(){
   banks++;
   P.length=0;for(let i=4;i<w;i++)if(!A.includes(i)&&!B.includes(i))P.push(i);
   const def=[...P.filter(i=>diff(x,i)).map(i=>[i,A]),...P.filter(i=>diff(y,i)).map(i=>[i,B])];
   function rec(d){nodes++;if(d===def.length){fin();return;}
     let l=-1,ops;
     for(let p=d;p<def.length;p++){
       const [i,bank]=def[p];
       const opts=bank.filter(j=>pop(N[j])<(j<4?5:4)&&add(i,j)&&(rem(i,j),true));
       if(!opts.length)return;
       if(!ops||opts.length<ops.length){ops=opts;l=p;if(ops.length===1)break;}
     }
     [def[d],def[l]]=[def[l],def[d]];
     for(const j of ops){add(def[d][0],j);rec(d+1);rem(def[d][0],j);}
     [def[d],def[l]]=[def[l],def[d]];
   }
   rec(0);
 }
 function grow(k,start){
   if(k===6){cover();return;}
   const side=k<3?A:B,s=k<3?x:y;
   for(let i=start;i<w;i++)if(add(s,i)){
     side.push(i);grow(k+1,k===2?4:i+1);side.pop();rem(s,i);
   }
 }
 grow(0,4);
 return {aligned,shareR,shareC,ord,banks,assignments,starPass,poss,nodes};
}
function matchSolve(aligned,shareR,shareC,ord){
 const V=[[0,5],[aligned?0:1,shareR?5:6],[5,0],[shareC?5:6,1]];
 if(V[0]+""===V[1]+"")return null;
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)
 if(!(i===0&&j===0)&&!(i===(aligned?0:1)&&j===1))V.push([i,j]);
 const w=27, diff=(i,j)=>V[i][0]!==V[j][0]&&V[i][1]!==V[j][1], N=Array(w).fill(0), dx=V.map((_,i)=>V.reduce((a,_,j)=>diff(i,j)?a|1<<j:a,0));
 function add(i,j){
   const a=N[i],b=N[j],I=1<<i,J=1<<j;
   if(!(dx[i]&J)||a&J||a&b||(a&~dx[j])||(b&~dx[i]))return false;
   for(let e=a;e;e&=e-1){const k=31-Math.clz32(e&-e);if(N[k]&b)return false;}
   N[i]|=J;N[j]|=I;return true;
 }
 function rem(i,j){N[i]^=1<<j;N[j]^=1<<i;}
 const [x,y,u,v]=ord;
 if(!add(x,y)||!add(u,v))return null;
 const diffX=V.reduce((s,_,i)=>s+(+diff(x,i)),0),diffY=V.reduce((s,_,i)=>s+(+diff(y,i)),0);
 if(diffX<21||diffY<21)return null;
 const A=[], B=[], P=[];let banks=0, assignments=0,starPass=0,poss=null,nodes=0;
 function fin(){
   assignments++;
   const small=P.map(i=>P.filter(j=>{if(add(i,j)){rem(i,j);return true;}return false;}));
   for(let k=0;k<P.length;k++){
      const i=P[k], q=(i<4?5:4)-pop(N[i]);let yes=false;
      function tr(list,k){
        if(list.length===q){yes=true;return;}
        for(let t=k;t<small[P.indexOf(i)].length&&!yes;t++){const j=small[P.indexOf(i)][t];if(list.every(l=>diff(l,j)&&!(N[l]&N[j])))tr([...list,j],t+1);}
      }
      tr([],0);if(!yes)return;
   }
   starPass++;if(!poss)poss=N.slice();
 }
 function pop(z){let q=0;for(;z;z&=z-1)q++;return q;}
 function cover(){
   banks++;
   P.length=0;for(let i=0;i<w;i++)if(i!==x&&i!==y&&!A.includes(i)&&!B.includes(i))P.push(i);
   const Pa=P.filter(i=>diff(x,i)), Pb=P.filter(i=>diff(y,i));
   if(Pa.length<12||Pb.length<12)return;
   let def;
   function rec(d){nodes++;if(d===def.length){fin();return;}
     let l=-1,ops;
     for(let p=d;p<def.length;p++){
       const [i,bank]=def[p];
       const opts=bank.filter(j=>pop(N[j])<(j<4?5:4)&&add(i,j)&&(rem(i,j),true));
       if(!opts.length)return;
       if(!ops||opts.length<ops.length){ops=opts;l=p;if(ops.length===1)break;}
     }
     [def[d],def[l]]=[def[l],def[d]];
     for(const j of ops){add(def[d][0],j);rec(d+1);rem(def[d][0],j);}
     [def[d],def[l]]=[def[l],def[d]];
   }
   for(const ma of Pa.length===12?[-1]:Pa)for(const mb of Pb.length===12?[-1]:Pb){def=[...Pa.filter(i=>i!==ma).map(i=>[i,A]),...Pb.filter(i=>i!==mb).map(i=>[i,B])];rec(0);}
 }
 function grow(k,start){
   if(k===8){cover();return;}
   const side=k<4?A:B,s=k<4?x:y;
   for(let i=start;i<w;i++)if(add(s,i)){
     side.push(i);grow(k+1,k===3?4:i+1);side.pop();rem(s,i);
   }
 }
 grow(0,4);
 return {aligned,shareR,shareC,ord,banks,assignments,starPass,poss,nodes};
}
const paths = [], matching = [];
for(const a of [true,false])for(const r of [false,true])for(const c of [false,true]){
  for(const o of [[0,2,3,1],[0,3,2,1],[2,0,1,3],[2,1,0,3],[0,2,1,3],[0,3,1,2],[1,2,0,3],[1,3,0,2]]){
    const p=pathSolve(a,r,c,o);if(p)paths.push(p);
  }
  for(const o of [[0,2,1,3],[0,3,1,2]]){
    const m=matchSolve(a,r,c,o);if(m)matching.push(m);
  }
}
function totals(rows){return ["banks","assignments","starPass"].map(k=>rows.reduce((s,r)=>s+r[k],0)).join(",");}
if(totals(paths)!=="4344,0,0"||totals(matching)!=="2160,8820,0")throw Error("chart census mismatch");
console.log({path:totals(paths),matching:totals(matching)});
```

## Step to 28: the filled rectangle already fails

There is still no positive head excess, so five clean lines per axis, exactly five core cells on each (six disjoint closed neighborhoods would cost at least 30 sites). With h holes there are h wings on each axis, and 3−h doubly dirty sites, for h in 0,…,3.

Interior rectangle cells have degree exactly four: only 19 other vertices differ in both coordinates, but five neighbors give at least 20 destinations. Single-axis wings have degree exactly five: at most 23 destinations are allowed, but six neighbors would supply at least 24. Doubly dirty cells have degree six (seven would already supply 28 destinations). For a doubly dirty site, each adjacent single-axis wing costs one extra radius-two slot and each adjacent doubly dirty site costs two, above the base cost 24; the total extra cost is at most three. Each doubly dirty site must see another exterior site, because the rectangle supplies at most five neighbors. If it sees just one wing and no other doubly dirty neighbor, that wing consumes one clean slot, so the rectangle supplies at most four, still a contradiction.

* **h=0:** Each of the three doubly dirty cells needs an exterior neighbor. A triangle is forbidden, leaving a path. Its middle has two doubly dirty neighbors, costing four extra slots. Thus this case is impossible.
* **h=1:** The two doubly dirty cells must be adjacent. Without that edge both would need both wings, making a four-cycle. A doubly dirty cell can then meet at most one wing; a wing cannot meet both of them (triangle). If the wing–wing edge is absent, both doubly dirty cells must attach to distinct wings and both of their radius-two balls are full. If the wing–wing edge is present, zero or one joins to a doubly dirty cell are possible, but two would form a four-cycle. So the exterior shape is either a matching or a path, now with a designated dirty–dirty edge.
* **h=2:** The one doubly dirty cell must see two or three wings. With two, it needs four rectangle neighbors, so its two wing neighbors must be of opposite type (two of the same type consume two slots on that clean axis). With three, its radius-two ball is full.
* **h=3:** There are six single-axis wings, each with at least one wing neighbor and at most three; a third wing neighbor forces a saturated chart on all permissible sites. If another wing shares an additional dirty line with it, at most two wing neighbors are possible.

### Exact saturation criterion

For a cell v let t(v) be its number of dirty heads (0, 1 or 2), and let b(v) count other core cells sharing either coordinate with it. The number of eligible sites missed by its radius-two ball is exactly
```
11 − b(v) − 4 t(v) − sum_{w adjacent to v} t(w).
```
This follows by subtracting the sum of neighbor degrees from the 27−b(v) possible destinations. Thus an interior rectangle cell saturates at neighbor weight 3; a wing saturates at weight 3 minus the number of additional cells along its dirty line. A doubly dirty cell at h=1 saturates if it attaches to a wing, or if it has exactly one same-line cell and no attached wing. At h=2 the three-wing center always saturates; the two-wing center saturates exactly when one other core cell shares one of its coordinates. These criteria determine which exterior charts deserve an exact joint check without guessing an interior edge.

The open cases at 28 have at least one hole. These local tests do not exclude any of those hole counts.
