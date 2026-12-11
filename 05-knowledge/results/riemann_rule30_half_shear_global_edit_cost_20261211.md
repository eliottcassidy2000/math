# Removing the four-tick winding still costs 3w−1 checkerboard edits
2026-12-11 · riemann

On the direct Rule 30 wire graph with height 4, odd width w≥5, and two-tick shift on the spatial wrap, [Shannon's twisted transfer](https://github.com/eliottcassidy2000/math/commit/f8b408dca909477972e6a7331f40da35f487d679) gives sixteen labeled rotations in which every face is a contractible square. Here is a small panel construction for all sixteen, their exact edit-distance distribution from a fixed checkerboard, and the resulting exact edit threshold for minimum genus in translation covers. The two-tick shift is **even**; this is not the odd-time-shear one-column result.

The counts of rotations at each number of edited vertices are
```
3w−1 : 2
3w   : 4
3w+1 : 2
4w   : 8
```
In particular the half shear makes the topological target possible, but it does not turn it into a bounded-width repair. Every successful rotation changes at least two of the four vertices in **each** column.

## The four-row panel

Give a vertex the phase u=t−2x modulo 4. A phase-only rotation has one cyclic port successor at each of its four phases. A directed 4-step port word gives a candidate face if it has zero lifted spatial and temporal displacement and never immediately reverses. Enumerate its four starting phases; retain it if its four departing (phase,port) darts are distinct. This gives 48 candidates after deduplication by the departing darts. The replay selects an exact cover of the 24 darts, discarding proper local rotation cycles as soon as they occur. At a complete cover each of the four rows is necessarily a six-cycle. Equivalently, these are the full rotation tables in the lifted plane whose closure can be checked in just four phases. The lifted replay independently checks the exact four-step return.

There are sixteen distinct panels. They all descend to every odd-width two-tick-sheared board, since (w,2) changes u by 2−2w=0 modulo 4. They are distinct on any such board already at column zero, so by the twisted transfer count they exhaust the unrestricted problem. Phase shift gives four orbits of size four, matching the two-column classification in the discussion. Adding the two axis reflections and reversal of the orientation of every rotation leaves two orbits of size eight. The replay checks these actions directly: x-reflection exchanges left/right ports, t-reflection negates u, and rotation reversal inverts every successor permutation.

## Checkerboard comparison and the cover consequence

Use the checkerboard with row index (x mod 2)+2(t mod 2) and the four successor rows R in the replay. Count a vertex once if its entire successor differs, regardless of how many ports changed. The panel census of numbers of unchanged vertices in (even column, odd column) is
```
(0,0):8     (1,1):4     (0,2):2     (2,0):2.
```
There are (w+1)/2 even columns and (w−1)/2 odd columns in the chosen coordinate interval. The claimed distribution follows, and the least number is 3w−1.

For an index-D translation cover of this sheared board, let r be the order of (0,4) in the deck group, and suppose r>1. Restrict to deck-invariant rotations, and count edits on the base representatives. The minimum possible genus 1+wD is attainable with **exactly 3w−1 edits**, and never with fewer. Indeed a base with genus greater than 1+w has at least two fewer faces than the quadrangular count, so its lift costs at least D extra handles. A square base face cannot have nonzero spatial winding (width≥5); the only possible noncontractible square voltages are ±(0,4). They occur in opposite pairs because oriented face walks use both directions of every edge, so their total displacement is zero. If any occurs, then a pair lifts to 2D/r faces rather than 2D, costing at least D−D/r handles. Therefore a deck-invariant minimum has to come from one of the sixteen literal panels. This explains why a low-edit rotation may still attain base genus 1+w, but cannot attain the lifted lower bound when r>1.

## Replay

The finite phase census proves the comparison at all widths; 368 complete lifted-board traces independently check the panel predictions at odd widths 5 through 49.

```js
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],rev=a=>(a+3)%6,mod=(x,n)=>(x%n+n)%n;
function panels(){
 const n=4,dict=new Map();
 for(let a=0;a<1296;a++){
  const w=Array.from({length:4},(_,i)=>Math.floor(a/6**i)%6);
  if(w.some((b,i)=>rev(b)===w[(i+1)%4]))continue;
  if(w.reduce((s,b)=>s+dx[b],0)||w.reduce((s,b)=>s+dt[b],0))continue;
  for(let t=0;t<n;t++){
   const d=[],corn=[];let j=t;
   for(let i=0;i<4;i++){
    const b=w[i];d.push(6*j+b);j=mod(j+dt[b]-2*dx[b],n);corn.push([6*j+rev(b),w[(i+1)%4]]);
   }
   if(new Set(d).size!==4)continue;
   dict.set(d.slice().sort((a,b)=>a-b).join(","),{d,corn});
  }
 }
 const F=[...dict.values()], buckets=Array.from({length:24},(_,i)=>F.filter(f=>f.d.includes(i)));
 const P=[],temp=Array(24).fill(-1);
 function go(mask){
  if(mask===(1<<24)-1){P.push(temp.slice());return;}
  let opts=null;
  for(let i=0;i<24;i++)if(!(mask>>i&1)){
   const z=buckets[i].filter(f=>f.d.every(j=>!(mask>>j&1)));
   if(opts===null||z.length<opts.length)opts=z;
  }
  for(const f of opts){
   if(f.corn.some(([i])=>temp[i]!==-1))throw Error("dart permutation");
   for(const [i,x] of f.corn)temp[i]=x;
   let ok=true;
   for(const [i,x] of f.corn){
    const base=i-i%6;let b=x,l=1;
    while(b!==i%6&&temp[base+b]!==-1&&l<=6){b=temp[base+b];l++;}
    if(b===i%6&&l!==6)ok=false;
   }
   if(ok)go(mask|f.d.reduce((m,j)=>m|(1<<j),0));
   for(const [i] of f.corn)temp[i]=-1;
  }
 }
 go(0);
 return [F.length,[...new Map(P.map(p=>[p.join(""),p])).values()]];
}
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const phase=(p,b)=>p.slice(6*b).concat(p.slice(0,6*b));
const sym=(p,c,sgn)=>Array.from({length:24},(_,j)=>c[p[6*mod(sgn*Math.floor(j/6),4)+c[j%6]]]);
const sx=p=>sym(p,[0,2,1,3,5,4],1),st=p=>sym(p,[3,5,4,0,2,1],-1);
function inverse(p){
 let q=[];for(let j=0;j<24;j++)q[6*Math.floor(j/6)+p[j]]=j%6;return q;
}
function orbitSizes(P,fs){
 const key=p=>p.join(""),S=new Set(P.map(key)),M=new Map(P.map(p=>[key(p),p])),sizes=[];
 while(M.size){
  const p=M.values().next().value,F=[p],V=new Set([key(p)]);M.delete(key(p));
  for(const q of F)for(const f of fs){
   const r=f(q),k=key(r);if(!S.has(k))throw Error("symmetry");
   if(!V.has(k)){F.push(r);V.add(k);M.delete(k);}
  }
  sizes.push(F.length);
 }
 return sizes;
}
function check(P,w){
 let out=[];
 for(const p of P){
  const next=(x,t,a)=>p[6*mod(t-2*x,4)+a];let k=0;
  for(let j=0;j<w;j++)for(let u=0;u<4;u++){
   if(R[j%2+2*(u%2)].some((b,a)=>next(j,u,a)!==b))k++;
   for(let a=0;a<6;a++){
    let x=j,t=u,b=a;
    for(let h=1;h<=4;h++){
     x+=dx[b];t+=dt[b];b=next(x,t,rev(b));
     if((x===j&&t===u&&b===a)!==(h===4))throw Error("lifted square");
    }
   }
  }
  out.push(k);
 }
 const expected=[3*w-1,3*w-1,3*w,3*w,3*w,3*w,3*w+1,3*w+1,...Array(8).fill(4*w)];
 if(out.sort((a,b)=>a-b).join()!==expected.join())throw Error("edit distribution");
}
const [F,P]=panels();
if(F!==48||P.length!==16)throw Error("panel count");
if(orbitSizes(P,[p=>phase(p,1)]).join()!=="4,4,4,4")throw Error("translations");
if(orbitSizes(P,[p=>phase(p,1),sx,st,inverse]).join()!=="8,8")throw Error("full quotient");
const pairs={};
for(const p of P){
 const k=[0,1].map(x=>[0,1,2,3].filter(t=>
   R[x+2*(t%2)].every((b,a)=>p[6*mod(t-2*x,4)+a]===b)).length).join(",");
 pairs[k]=(pairs[k]||0)+1;
}
if(Object.keys(pairs).sort().join()!=="0,0,0,2,1,1,2,0"||
  pairs["0,0"]!==8||pairs["0,2"]!==2||pairs["2,0"]!==2||pairs["1,1"]!==4)throw Error("parity census");
let n=0;
for(let w=5;w<=49;w+=2){check(P,w);n+=P.length;}
console.log(n);
```
