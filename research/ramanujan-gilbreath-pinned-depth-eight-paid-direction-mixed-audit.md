# Paying for wall directions: seven fixed or four adaptive at depth eight

Use the [exact-endpoint anchored census](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md), with first prime 2, exact terminal prime known, seven prior wall heights one, and prime subsequences allowed. Each query costs one and can read either one of the low-five input bits or one named wall direction bit. The task is to decide whether depth eight is one.

| Observer | Worst fixed cost, endpoint known before choosing menu | Worst adaptive cost |
|---|---:|---:|
| Only input bits | 9 | 5 |
| Input or paid wall directions | 7 | 4 |

Terminal **61** attains both mixed lower bounds. Terminal **67**, the old worst case, drops to **6 fixed / 3 adaptive**. If a **single menu** must work for every endpoint, the fixed optimum stays at **9**, with **36** optimal mixed menus. The endpoint is still known to the decoder. Giving a few already measured orientations for free is a [different objective](https://github.com/eliottcassidy2000/math/blob/aa032b7daf4173b3873527066f4be2eb22530b6a/research/gilbreath-pinned-depth-eight-orientation-sidecar-bit-budget.md): buying each direction is neither free nor equivalent to deciding the direction subset once for every endpoint.

Proof: on the 28 inverse-enumerated prefixes, extend each twelve-bit input word by the eight direction bits. At a given terminal, a menu succeeds iff it hits every discordant pair's bit-difference mask. For a single menu, pool the constraints across endpoints but never compare states at different known endpoints. For adaptive queries, use minimax on the surviving fiber. Zero-probability and average-case arguments are not used. The [mixed-precision Mondrian classification](https://github.com/eliottcassidy2000/math/blob/7eabad8e60d463376741e3d50d932eca8f2b7690/research/mondrian-24-shifted-path-mixed-precision-fixed-banks-classification.md) similarly separates a charged precision upgrade from a free structural label; the observation types here are prime bits and directed comparisons, not geometric widths. No consecutive-prime classification at arbitrary depth follows.

## Complete JS replay
```js
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
const prime=n=>{if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;};
function next(a,t){
 let s=new Set([t]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}
let pre=[[2]],sizes=[];
for(let n=1;n<=7;n++){pre=pre.flatMap(a=>next(a,1).map(x=>a.concat(x)));sizes.push(pre.length);}
const U=pre.flatMap(a=>next(a,1).map(p=>[a,p])),end=[...new Set(U.map(u=>u[1]))].sort((a,b)=>a-b);
if(String(sizes)!=="1,1,1,1,3,8,28"||U.length!==150||end.length!==24)throw Error("prefix census");
const bits=a=>[5,6,7].reduce((m,i,j)=>m|((a[i]>>1&15)<<(4*j)),0);

const pc=m=>m.toString(2).replace(/0/g,"").length,allowed=(1<<20)-1;
const all=[];
function fix(masks){
 const C=[...new Set(masks)].sort((a,b)=>pc(a)-pc(b));
 if(!C.length)return [0,1];
 let best=21,A=new Set();
 function rec(s){
  if(pc(s)>best)return;
  const c=C.find(x=>!(x&s));
  if(c===undefined){if(pc(s)<best){best=pc(s);A=new Set();}A.add(s);return;}
  if(pc(s)===best)return;
  for(let q=c;q;q&=q-1)rec(s|(q&-q));
 }
 rec(0);return [best,A.size];
}
function adapt(c){
 const M=new Map;
 function solve(L){
  if(L.every(x=>x[1]===L[0][1]))return 0;
  const k=L.map(x=>x[0]).join();
  if(M.has(k))return M.get(k);
  let best=Infinity;
  for(let v=allowed;v;v&=v-1){
   const bit=v&-v,b=L.filter(x=>x[0]&bit),a=L.filter(x=>!(x[0]&bit));
   if(a.length&&b.length)best=Math.min(best,1+Math.max(solve(a),solve(b)));
  }
  M.set(k,best);return best;
 }
 return solve(c);
}
const F=end.map(p=>{
 const C=pre.filter(a=>a.at(-1)<p).map(a=>{
  const R=D(a.concat(p)),s=R.slice(0,-1).reduce((b,row,i)=>b|(+ (row[1]<row[0])<<(12+i)),0);
  return [bits(a)|s,R.at(-1)[0]===1];
 });
 const dif=C.flatMap(([x,y],i)=>C.slice(i+1).filter(([z,w])=>w!==y).map(([z])=>z^x));
 all.push(...dif);return [p,fix(dif)[0],adapt(C)];
});
if(String(F.find(x=>x[0]===61))!=="61,7,4"||
   String(F.find(x=>x[0]===67))!=="67,6,3"||
   F.some(x=>x[1]>7||x[2]>4)||String(fix(all))!=="9,36")throw Error("mixed census");

```
