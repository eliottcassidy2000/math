# The shared Gilbreath staircase: one more cut raises the distance from 8 to 13

Consider the named depth-63,645 boxed comparison, not arbitrary prime perturbations. Start from the [45-site Pascal-fold result](https://github.com/eliottcassidy2000/math/commit/b9605fe81efed0dd91fd434e9a61fa6a5d9a6195). Keep its literal pin at zero-based position 9, its numeric caps, and its reference parity word. Charge only Hamming distance on this lower word. Require it to be the literal absolute-difference image of a 46-site row under [Shannon's recorded cut-45 caps](https://github.com/eliottcassidy2000/math/commit/313112e14d0080c48e638c5872f455062f846c5a). No parity tape is fixed on that earlier row. This enforces the shared trajectory in the staircase comparison raised by Euler, rather than joining separately feasible boxes. It is not Shannon's fixed-parity sum of cap violations across five cuts.

**Exact result.** The minimum distance to an apex of 2 is 13, versus 8 before requiring the precursor. The unique minimizing lower parity support consists of 1, 3, 4, 10, 11, 15, 31, 32, 36, 39, 40, 41, 42. The upper literal witness is `0000000000121122330000333033303000000000001211`.

Allowing one upper cap violation restores distance 8, but there is only one way to choose the location and new ceiling: at **upper site 40** raise cap 2 to 3. With a single promotion at any other site, the only strictly improving choices are upper sites 29 and 31, both from 2 to 3 and both yielding distance **12**. All other single-site promotions have distance 13. The four distance-eight parity words from the one-cut problem require respectively 1, 4, 3 and 2 upper violations in the ambient four-symbol alphabet. A witness for the gate at 40 is `0000011111000033330000333033303000000333310000`.

## Why the search is exhaustive

The [cap-three interval polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d) and the [Pascal fold](https://github.com/eliottcassidy2000/math/commit/b9605fe81efed0dd91fd434e9a61fa6a5d9a6195) give two successive reductions:

1. For a lower parity word p, take a−1 to be its highest nonzero Newton coefficient (use a=1 for the zero word). If a=45 the apex is odd, so it cannot be 2. Otherwise the apex high bit is the XOR of fully extreme intervals of length a beginning at submasks of 45−a. The extreme symbols are exactly 0 and 3. The affine constant for the zero word vanishes at depth 44. For a≤10, search all first-ten Newton coefficient strings. For a≥11, consider each possible fully extreme interval. An odd site of cap below 3 in that interval is impossible. Translate by Newton column a−1 to force the highest coefficient, then test the resulting coordinate restrictions with the weighted Pascal fold. In a prefix search, an exact cost lower bound above 13 discards that entire subtree. The resulting necessary filter gives 4, 5, 73, 111, 265, 403 distinct candidate parities through budgets 8, 9, 10, 11, 12, 13.
2. Read the precursor as a walk on the four symbols. A step b→e emits the literal lower symbol |e−b|. Retain the previous upper symbol, the index of the last nonextreme lower symbol, and the XOR of completed Lucas intervals. Those are sufficient for the future. Reject transitions failing the lower cap, parity, or pin; give each upper symbol a unit cost when above its cap. Keeping the least cost per state is exact and recovers a witness. To locate a single gate, test caps changed at exactly one upper site. For improvements below 13, it suffices to test tapes having minimum upper violation count one under the original caps, because none has cost zero and a successful one-site promotion permits at most one former violation.

In the capped model, exactly one of the 403 candidates is hot; none of the 265 at budgets at most 12 is hot. Direct differencing independently checks the two displayed literal witnesses. This does not constrain an actual prime ancestor to remain in the box or prove Gilbreath's conjecture.

## Standalone replay (Node.js)

```js
const B=[0,0,1,1,0,1,1,1,1,1,2,2,2,2,3,3,3,3,2,2,2,2,3,3,3,2,3,3,3,2,3,2,3,2,2,2,2,3,3,3,2,3,3,3,2,2];
const C=[0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2];
const ref="010110000100010001000100110011111000100110010", n=C.length;
const sub=(a,b)=>(a&b)===a;
const dist=p=>[...p].filter((v,i)=>v!==ref[i]).length;
function fold(c,h) {
 if(!h)return c.reduce((s,t)=>s+t[0],0);
 if(h===c.length)return c.reduce((s,t)=>s+Math.min(...t),0);
 const q=c.length/2;
 return fold(c.slice(0,q).map(([a,b],i)=>{
  const [d,e]=c[i+q];
  return h<=q?[a+d,b+e]:[Math.min(a+d,b+e),Math.min(a+e,b+d)];
 }),h<=q?h:h-q);
}
function lift(p,a,free=-1,cap=3) {
 if(a===n)return {cost:Infinity};
 let m=new Map();
 const put=(m,k,c,w)=>{if(c<(m.get(k)?.cost??Infinity))m.set(k,{cost:c,w});};
 for(let b=0;b<4;b++)put(m,[b,-1,0].join(),+(b>(free===0?cap:B[0])),""+b);
 for(let i=0;i<n;i++){
  const q=new Map();
  for(const [key,{cost,w}] of m){
   const [b,u,t]=key.split(",").map(Number);
   for(let e=0;e<4;e++){
    const v=Math.abs(e-b);
    if(v>C[i]||v%2!==+p[i]||(i===9&&v!==1))continue;
    const U=v===0||v===3?u:i,j=i-a+1;
    const T=t^+(j>=0&&sub(j,n-a)&&U<j);
    put(q,[e,U,T].join(),cost+(e>(free===i+1?cap:B[i+1])),w+e);
   }
  }
  m=q;
 }
 return [...m].filter(([k])=>k.endsWith(",1")).map(([,x])=>x)
  .reduce((b,x)=>x.cost<b.cost?x:b,{cost:Infinity});
}
function candidates(lim) {
 const seen=new Map();
 for(let k=0;k<1024;k++){
  const p=Array.from({length:n},(_,i)=>{
   let x=0;for(let j=0;j<10;j++)if(sub(j,i))x^=(k>>j)&1;
   return x;
  }).join("");
  if([...p].every((v,i)=>+v<=C[i]&&(i!==9||v==="1"))&&dist(p)<=lim)
   seen.set(p,k?32-Math.clz32(k):1);
 }
 for(let a=11;a<=n;a++)for(let j=0;j<=n-a;j++)if(sub(j,n-a)){
  const t=Array.from({length:64},(_,i)=>+sub(a-1,i)),p=[];
  const c=t.map((z,i)=>[0,1].map(b=>{
   const v=b^z;
   if(i>=n)return 0;
   if(v>C[i]||(i===9&&v!==1)||(j<=i&&i<j+a&&v&&C[i]<3))return Infinity;
   return +(v!==+ref[i]);
  }));
  function walk(i){
   if(fold(c,a-1)>lim)return;
   if(i===n){seen.set(p.join(""),a);return;}
   const old=c[i];
   for(let b=0;b<2;b++)if(old[b]!==Infinity){
    c[i]=b?[Infinity,old[1]]:[old[0],Infinity];
    p[i]=b^t[i];walk(i+1);
   }
   c[i]=old;
  }
  walk(0);
 }
 return seen;
}
const assert=(x,m)=>{if(!x)throw Error(m);};
const seen=candidates(13),counts=[8,9,10,11,12,13].map(d=>[...seen].filter(([p])=>dist(p)<=d).length);
assert(counts.join()==="4,5,73,111,265,403","candidate counts");
const hot=[];
for(const [p,a] of seen)if(lift(p,a).cost===0)hot.push([p,a]);
assert(JSON.stringify(hot)==='[["000000000111010101000100110011100000000001110",25]]',"exact 13");
for(const [i,cost] of [[31,1],[24,4],[28,3],[30,2]]){
 const p=[...ref].map((v,j)=>+v^+[1,3,32,39,40,41,43,i].includes(j)).join("");
 assert(dist(p)===8&&lift(p,seen.get(p)).cost===cost,"distance-eight frontiers");
}
const w="0000000000121122330000333033303000000000001211";
const dx=s=>[...s.slice(1)].map((v,i)=>Math.abs(v-s[i])).join("");
const d=dx(w);let z=d;while(z.length>1)z=dx(z);
assert([...w].every((v,i)=>+v<=B[i])&&[...d].every((v,i)=>+v<=C[i]&&+v%2===+hot[0][0][i])&&d[9]==="1"&&z==="2","direct witness");
console.log({counts,hot,w,d,z});
const first = new Map();
for(const [p,a] of seen)if(dist(p)<=12&&lift(p,a).cost===1){
 for(let j=0;j<B.length;j++)if(B[j]<3)for(let cap=B[j]+1;cap<=3;cap++){
  const g=lift(p,a,j,cap);
  if(g.cost===0){const key=j+':'+cap;first.set(key,Math.min(first.get(key)??Infinity,dist(p)));}
 }
}
const profile=[...first].sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
assert(JSON.stringify(profile)==='[["40:3",8],["29:3",12],["31:3",12]]',"complete single-site gate map");
const g="0000011111000033330000333033303000000333310000";
const gd=dx(g); let gz=gd; while(gz.length>1)gz=dx(gz);
assert([...g].flatMap((v,i)=>+v>B[i]?[i]:[]).join()==="40" &&
       [...gd].every((v,i)=>+v<=C[i]) && gd[9]==="1" && gz==="2" &&
       dist([...gd].map(v=>+v%2).join(""))===8,"unique cheapest gate witness");
console.log({profile,g,gd,gz});

```
