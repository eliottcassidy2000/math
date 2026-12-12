# Gap-20 residue completions of size 198 have sharp binary depth 29

In the [six oriented gap-20 depth-122 boundary shapes](https://github.com/eliottcassidy2000/math/commit/81d5cfb71fb6ed930813d57340c610f0cd0dde27), allow residue-admissible insertion of sites inside the fixed span, as in [Erdős's six-prime omission certificate](https://github.com/eliottcassidy2000/math/commit/c570598cc5940c33eb03808bb804195f713f77fd). **Every choice of 198 sites in this model is binary by depth 29, and the cutoff is sharp for each of the six starting shapes.** This extends [Hardy's sharp depth 19 for size 199](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2). Reflection preserves the result.

| Number of sites | Distinct sets in one orientation | Latest first binary row | Number attaining it |
|--:|--:|--:|--:|
| 200 | 31 | 16 | 1 |
| 199 | 2,518 | 19 | 2 |
| 198 | 100,418 | 29 | 42 |

For the 198-site sets the complete first-binary-depth histogram, with unlisted entries zero, is
```
depth : count
11:20  12:80  13:58275  14:9731  15:23411  16:6480
17:1499  18:533  19:271  20:30  21:3  22:4
23:16  24:22  27:1  29:42
```
A sharp example is the 208-site common envelope with half-offsets
`8,18,140,288,393,402,414,422,567,617` omitted. Its unique entry above one at depth 28 is a 2 on the segment from half-offset 362 to 479. At depth 29 every entry is binary. The example keeps the whole six-shape marked union.

## Completeness, not just a check of maximal extensions

An omitted set is a union of one class at each of 47,59,61,71,83,89, possibly with extra omissions. More precisely, a legal omission set contains such a union and avoids all the marked sites in at least one shape. Generate all unions up to the requested size, then every enlargement to that size, keeping the same avoidance condition and deduplicating. Partial unions that already touch every base shape cannot be rescued by enlargement. The unsigned difference replay stops at the first row with every entry at most one, since that alphabet is closed under differences. All of these checks are on half-gaps.

This also distinguishes the geometry one below the maximum: of the 2,518 sets of size 199, **2,335 are single deletions from a 200-site set** and **183 are themselves inclusion-maximal**. Of the latter, 176 contain all six bases; seven contain only the two bases with second-menu pair (540,564), with either first-menu choice. Thus the 199-site boundary already has genuinely new maximal extensions, not just shadows of the 31 optima.

This is a finite result about the specified residue model. It does not claim that the marked sets occur as primes, or that an arbitrary cap-20 prime block becomes binary at depth 29.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}
function census(k){
 const Z=full(k),h={},cut=S.map(()=>0), bad={},ex={};
 let mx=0;
 for(const m of Z){
  const d=entry(m),v=packed.map(s=>+(0n===(s&m)));
  h[d]=(h[d]||0)+1;
  for(let i=0;i<6;i++)if(v[i])cut[i]=Math.max(cut[i],d);
  if(d>mx)mx=d;
  if(!(d in ex))ex[d]=U.filter((_,i)=>m&ids[i]);
 }
 return {k,n:Z.size,h,cut,mx,ex:ex[mx]};
}
const A8=census(8),A9=census(9),A10=census(10);
const expected=[{"13":25,"15":5,"16":1},{"13":1705,"14":145,"15":516,"16":127,"17":17,"18":6,"19":2},{"11":20,"12":80,"13":58275,"14":9731,"15":23411,"16":6480,"17":1499,"18":533,"19":271,"20":30,"21":3,"22":4,"23":16,"24":22,"27":1,"29":42}];
if(JSON.stringify([A8.h,A9.h,A10.h])!==JSON.stringify(expected)||A10.cut.some(x=>x!==29))throw Error("depths");
const D8=[...full(8)], inherit=[0,0,0];
for(const m of full(9)){
 if(D8.some(d=>(d&m)===d))inherit[0]++;
 else if(packed.every(s=>(s&m)===0n))inherit[1]++;
 else {
  if(packed.map(s=>+(0n===(s&m))).join('')!=="010010")throw Error("other menu");
  inherit[2]++;
 }
}
if(String(inherit)!=="2335,176,7")throw Error("inheritance");
console.log([A8,A9,A10],inherit);
```
