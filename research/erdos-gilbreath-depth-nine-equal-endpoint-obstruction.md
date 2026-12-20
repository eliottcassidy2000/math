# Equal endpoint distances do not imply equal midpoint entries

In the depth-nine integer difference cone, with base entries in [0,M] and apex M−d, compare the usual objective min(dist(x_L,{0,M}),dist(x_R,{0,M})) to the same objective with the additional constraint x_L=x_R. There is an exact separation:
 
| Cap M | Deficit d | Free optimum | Optimum with equal entries |
|---:|---:|---:|---:|
| 27 | 4 | 13 | 12 |
| 35 | 5 | 17 | 16 |

The [all-cap five-deficit law](https://github.com/eliottcassidy2000/math/blob/75cd04b2fae5af88499486ac57f24754e75dcd6c/research/gilbreath-depth-nine-small-deficits-affine-cap-census.md) gives the free values. The free optimizers must use opposite midpoint entries, 13 and 14 or 17 and 18 respectively, and not just the same midpoint read twice. Every witness below also attains its ambient cap.

## One centered family at unbounded caps

For q≥3 the row
```
[4q+1, 2q, 7q+4, 0, 8q+3, 0, 0, 2, q+3, 4q+2]
```
has apex 7q+2, cap 8q+3 and both endpoint distances 4q+1. This attains the elementary midpoint ceiling at every such cap for that deficit q+1, without a small-deficit enumeration. Indeed, its row after five updates is (0,7q+2,7q+2,7q+2,7q+2), as one verifies by binary absolute differences; the four remaining rows keep 7q+2 in the left corner. The lower equal-entry witnesses at caps 27 and 35 are respectively
```
[12,4,0,0,27,4,23,8,27,12]
[16,12,6,2,0,0,35,5,30,16]
```
and give apexes 23 and 30.

## Exhaustive exact exclusion at the two caps

Complementing all base entries preserves the first difference row and hence the apex, so it is enough to exclude the two lower midpoint entries. Each cone gives at least one marked larger-parent history. At a reverse step the new marked parent is the previous mark plus the sibling, so the nonnegative sibling entries together with the final mark's deficit give a composition of d. Once those numbers and the turns are fixed, the mark and sibling are fixed at every row. On either flank every next parent is the inward parent plus or minus its old known child, and keeping it in [0,M] is exactly the feasibility test. The two flanks share the whole mark history and loss tape; thus their existence results join if and only if both pass for that *same* plan. Reflection lets us fix the first turn when the two endpoint entries agree. No prime congruences are used. The exclusion covers every base with the given ambient cap, and in particular ones actually attaining it.

```js
function pinned(M,d,left,right){
  const n=9, W=Array(n).fill(0), loss=Array(n+1), rem=Array(n+1);
  let plans=0;
  const sides=[0,1].map(()=>Array.from({length:n+1},()=>Array(n)));
  function flank(s,goal){
    const rows=sides[s];
    return step(0,0);
    function step(k,len){
      if(k===n) return (len?rows[k][len-1]:M-loss[n])===goal;
      const grow=+(W[k]!==s), old=rows[k], out=rows[k+1];
      if(grow) out[0]=loss[k];
      return scan(0,grow?loss[k]:M-rem[k+1]);
      function scan(j,y){
        if(j===len) return step(k+1,len+grow);
        const z=old[j];
        if(y+z<=M){out[j+grow]=y+z;if(scan(j+1,y+z))return true;}
        if(z>0&&y-z>=0){out[j+grow]=y-z;if(scan(j+1,y-z))return true;}
        return false;
      }
    }
  }
  for(let mask=0;mask<(1<<(n-(left===right?1:0)));mask++){
    for(let k=0;k<n;k++)W[k]=left===right?((mask<<1)>>k)&1:(mask>>k)&1;
    if(walk(0,d))return {yes:true,plans};
    function walk(k,r){
      rem[k]=r;
      if(k===n){loss[k]=r;plans++;return flank(0,left)&&flank(1,right);}
      for(let j=0;j<=r;j++){loss[k]=j;if(walk(k+1,r-j))return true;}
      return false;
    }
  }
  return {yes:false,plans};
}
function apex(A){
  while(A.length>1) A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));
  return A[0];
}
for(const [M,d,N,w] of [
  [27,4,183040,[12,4,0,0,27,4,23,8,27,12]],
  [35,5,512512,[16,12,6,2,0,0,35,5,30,16]]
]){
  const h=Math.floor(M/2);
  const hit=pinned(M,d,h,h);
  if(hit.yes||hit.plans!==N||apex(w)!==M-d)throw Error(JSON.stringify(hit));
}
```

The strict separation is another version of the project's [marked root vs. unmarked observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): collapsing the two reflected endpoint values is harmless for computing one deviation but not for joining two marked histories. This is a finite-cone result and an unrestricted synthetic family, not prime adjacency.
