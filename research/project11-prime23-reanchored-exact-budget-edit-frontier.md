# Exact marked repair frontier at every final packet budget at 23

Fix the [415-root optimal orbit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b847f9fb5db2b79f101df31326e857393adf3375/sources/project11-fully-split-wild-determinant-minimum-at-twenty-three.md) and complete the population by putting five packets at the old zero. Choose a new origin for free **among the charts which still need a spare**, then edit the multiplicities in that one chart. Cost is the L1 distance of the two multiplicity vectors. The [three-edit result](https://github.com/eliottcassidy2000/math/blob/f8ad8dd9248254d47335f515d3d2cfac0d4db1d0/research/littlewood-wild-packet-mixed-reanchoring-edit-distance.md) optimizes without a budget; the [six-edit result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f292435fbbd9d95fa26f7fc85fa3cb8292c4f644/sources/project11-prime23-marked-inventory-edit-distance.md) fixes the budget at 20. The full exact frontier is:

| Final packets B | Min edits | Named origins and counts where listed |
|---:|---:|:---|
| 20 | 6 | 0 (3) |
| 21 | 5 | 0 (5) |
| 22 | 6 | 0 (19), 4 (1), 7 (1) |
| 23 | 5 | 0 (8) |
| 24 | 4 | 10 (1) |
| 25 | 3 | 6 (1), 15 (1) |
| 26 | 4 | 1,4,5,7,14,15,16,17,19 (12 total) |
| ≥27 | B−22 | full-support construction |

Below 20 the global census excludes every no-spare inventory. The sharp cost is **not monotone near 21–23**: paying one extra packet above 21 forces an extra edit, and the original chart is again the only winner at 23. The 24-packet optimum makes one deletion and three additions from origin 10, rather than just adding. In new coordinates it deletes 21 and adds 1, 11 and 12. The 25- and 26-packet optima are additive at their respective chosen origins.

For B≥27, no eligible source has more than 22 packets, so at least B−22 edits are necessary. Origin 6 has five holes and excess multiplicity 4 at residue 17 and 1 at residue 2. Add one at each hole; the top mark becomes 4·17+2≡1. Full support makes the displacement matrix the invertible scaled Vandermonde. For subsequent additions choose a label other than the negative of the current top mark, and retain full support. This pays precisely the lower bound. Dilation changes neither eligibility nor distances. The result concerns the local split determinant at every cluster depth via the cited lift, not arbitrary interleaving of origin changes and edits.

## Census replay

This is the prior exact neighbor enumeration, now using budget-specific L1 shells, and selecting the first *global* shell with a witness. Deduplication follows because each signed difference has unique disjoint sorted positive and negative multisets. Stop both the search and the claim at the first shell where a witness appears.

```js
const p=23,H=[2,11,20,21,22],M=x=>(x%p+p)%p, inv=Array.from({length:p},(_,x)=>Array.from({length:p},(_,i)=>i).find(i=>i*x%p===1)||0);
const ell=Array.from({length:p},(_,t)=>{let x=1,r=0;for(let j=1;j<p;j++){x=x*t%p;r=M(r+x*inv[j])}return r});
const Q=Array.from({length:p},(_,c)=>Array.from({length:p},(_,u)=>M(c*ell[M(u*inv[c])])));
const m=Array.from({length:p},(_,x)=>x===0?5:H.includes(x)?0:x===8?2:1);
function scan(a,goal,d){
 const V=Array.from({length:p},(_,u)=>u?m[M(u+a)]:0),w=23-m[a], del=Array(p).fill(0);
 const g=V.reduce((s,v,u)=>s+u*v,0);
 function scanShell(d){
  let n=0,first=null,bw={};
  function accept(g, ww){
   if(g%p===0)return;
   for(let c=1;c<p;c++)if(!V[c]){let x=0;for(let u=1;u<p;u++)x+=Q[c][u]*V[u];if(x%p!==0)return;}
   n++;bw[ww]=(bw[ww]||0)+1; if(!first)first=V.slice();
  }
  function plus(i,lo,g,ww){if(!i)return accept(g,ww);for(let u=lo;u<p;u++)if(!del[u]){V[u]++;plus(i-1,u,g+u,ww);V[u]--;}}
  function minus(i,lo,g,adds,ww){if(!i)return plus(adds,1,g,ww);for(let u=lo;u<p;u++)if(V[u]){V[u]--;del[u]++;minus(i-1,u,g-u,adds,ww);del[u]--;V[u]++;}}
  for(let r=0;r<=d;r++){let ww=w+d-2*r;if(goal!==null?goal!==ww:ww<20)continue;minus(r,1,g,d-r,ww);}
  return n?{d,n,bw,first}:null;
 }
 return scanShell(d);
}

const ref = [[[0,3]],[[0,5]],[[0,19],[4,1],[7,1]],[[0,8]],[[10,1]],
 [[6,1],[15,1]],[[1,1],[4,2],[5,1],[7,1],[14,1],[15,1],[16,2],[17,2],[19,1]]];
const dist = [6,5,6,5,4,3,4];
for(let b=20;b<=26;b++){
 let hit=false;
 for(let d=0;d<=6;d++){
  let found=[];
  for(let a=0;a<p;a++){
   const w=23-m[a];
   if(w===23 || Math.abs(b-w)>d || ((b-w-d)&1))continue;
   const v=scan(a,b,d);if(v)found.push([a,v.n]);
  }
  if(found.length){
   if(d!==dist[b-20] || JSON.stringify(found)!==JSON.stringify(ref[b-20]))
    throw Error(JSON.stringify([b,d,found]));
   hit=true;break;
  }
 }
 if(!hit)throw Error("no witness for "+b);
}
```
