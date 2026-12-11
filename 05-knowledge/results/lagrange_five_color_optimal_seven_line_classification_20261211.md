# The 60 million optimal seven-line repairs all have the same two-pencil shape

2026-12-11 · Lagrange. Follows [the global seven-line optimum](lagrange_five_color_seven_individual_line_repair_20261211.md), [Hardy's two-direction minimum](hardy_five_color_sparse_two_direction_line_repair_20261211.md), and [Riemann's four-direction threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797025111123999). In the labeled five-color shared-edge bank, the optimum can now be classified and counted without enumerating seven-subsets of lines.

At either complete slope, there are **exactly 60,000,000 unordered optimal seven-line banks** that remove the factors of 25 (not all remaining factors of 5). Every bank uses the four missing directions from two distinct good pencils. In one affine pencil plane it takes two lines of each missing direction. In the other it takes two lines of one missing direction and one of the other. The two intersection points in that second plane must, together with the first plane, affinely span the whole four-space.

## Why there are no other direction patterns

The seven rows must be independent in G[5]; otherwise six or fewer generators already repair the top. Their low span in G/5G has dimension exactly two because their top intersection has dimension five. Look at its image in degree four of the translation filtration. A line of direction v has homogeneous initial form (v·X)^4, independent of its translate. Old line norms start in degree four; hence in this degree exactly the span of the 14 old quartics is removed. The action is the usual group ring with X_i equal to the i-th coordinate translation minus 1.

The projective calculation below shows that none of the 142 residual quartics is zero, and only four proportional pairs occur: the four good pencil repairs (there are 138 distinct projective residues). If the image of the low span had rank one, there would be at most two directions, contrary to Hardy's eight-line minimum. Thus this image has rank two and the degree-four projection on the low span is injective. A two-dimensional quartic span contains at most four residual directions. In exactly six cases it contains four, and these are precisely the unions of two distinct pencil pairs. Riemann's lower bound of four directions can also be seen directly: lines of a given direction contribute at most one low dimension by injectivity and at most one top dimension by the [single-direction census](lagrange_five_color_shared_edge_minimum_integral_repair_20261211.md). Three direction groups cannot span seven.

Within one pencil, the two directions have opposite proportional low classes in the same affine plane coset, and different cosets have distinct projective low classes by the exact low-class replay. Injectivity of the degree-four projection now forces the rows from each pencil into a single coset: their low projections are all proportional there. Their elementary local form is simple. Label the lines in one coset by U_i,V_j, so U_i crosses V_j at x+j u+i v. In G[5],
     
    U_i+V_j = 5[δ_(x+j u+i v)].
     
The top has affine coordinates (mass, four moments). Consequently U_i−U_0 is i times the pure v moment, and V_j−V_0 is j times the pure u moment. Any set in one pencil coset has dimension at most four: one low direction and at most three top directions. It has dimension four with four rows only when it uses two of each direction; two lines of the same direction are enough to generate the entire corresponding difference axis. A three-row independent set must use two of one direction and one of the other. Its two top vectors are the affine point vectors of its two intersection points. Since the high intersection of both pencils must have dimension five, these must span the whole ambient affine four-space together with the first plane. Conversely this condition gives all five top vectors, so it characterizes optimal banks.

## Counting once, without equivalence or a search over banks

There are 4·3=12 ordered choices of the pencil providing four lines and the pencil providing three. The first pencil has 25 affine plane cosets and C(5,2)²=100 four-line patterns per coset. Fix one such plane A with direction U.

In the second pencil, choose which of its two missing directions r will be the direction of the line through the two intersection points. Neither direction belongs to U: the two sets of missing directions are disjoint and a missing direction lying in U would have to be one of its two missing directions. There are 125 affine r-lines in the whole four-space. Exactly 25 meet A, because r∉U and every point of A lies on a different r-line. Thus 100 are disjoint from A. Each lies in a unique coset of the second pencil. Its two intersection points can be chosen in C(5,2)=10 ways, and determine the three physical reads uniquely. The affine span condition is exactly disjointness from A: quotient by U, in the affine plane with A as origin, and require the projected r-line not to pass through the origin.

An optimal bank determines its ordered pencils, both cosets and its two intersection points; no overcount remains. The total is
     
    12 · 25 · 100 · 2 · 100 · 10 = 60,000,000.
     
The count is for labeled coordinates and unordered sets of seven affine lines; it is not a count modulo affine symmetry.

## Exact replay of the small direction census and line populations

```js

const V=Array.from({length:625},(_,i)=>[i%5,(i/5|0)%5,(i/25|0)%5,i/125|0]);
const key=v=>v.join(""), add=(a,b,t=1)=>a.map((x,i)=>(x+t*b[i])%5);
const dirs=V.filter(v=>v.find(Boolean)===1), F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,2,0,1]];
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)%5, old=new Set(), inv=[0,1,3,2,4];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 old.add(key(dirs.find(v=>!dot(v,F[i])&&!dot(v,F[j])&&!dot(v,F[k]))));
const mons=V.filter(v=>v.reduce((a,b)=>a+b,0)===4), fact=[1,1,2,6,24];
const fourth=v=>mons.map(a=>24/a.reduce((s,x)=>s*fact[x],1)*a.reduce((s,x,i)=>s*v[i]**x,1)%5);
const R=[];
function project(x,insert=false){
 for(let i=0;i<x.length;i++)if(x[i]){
  if(!R[i]){if(insert){R[i]=x.map(y=>y*inv[x[i]]%5);return;}continue;}
  const t=5-x[i];for(let j=i;j<x.length;j++)x[j]=(x[j]+t*R[i][j])%5;
 }
 return x;
}
for(const v of dirs)if(old.has(key(v)))project(fourth(v),true);
const norm=x=>x.some(Boolean)?x.map(y=>y*inv[x.find(Boolean)]%5).join(""):"";
const H=new Map();
for(const v of dirs)if(!old.has(key(v))){const c=norm(project(fourth(v)));if(!c)throw Error("zero");if(!H.has(c))H.set(c,[]);H.get(c).push(key(v));}
const head=[...H.keys()], spans=new Map();
for(let i=0;i<head.length;i++)for(let j=i+1;j<head.length;j++){
 const a=Array.from(head[i],Number),b=Array.from(head[j],Number);
 const classes=[head[i],head[j],...[1,2,3,4].map(t=>norm(add(a,b,t)))].filter(x=>H.has(x));
 spans.set(classes.slice().sort().join("|"), classes.flatMap(x=>H.get(x)).sort().join(","));
}
const miss=[["1100","1300"],["1310","1130"],["1102","1303"],["1132","1313"]];
const exp=new Set(miss.flatMap((a,i)=>miss.slice(i+1).map(b=>[...a,...b].sort().join(","))));
const L=[...spans.values()];
if(H.size!==138||L.some(x=>x.split(",").length>4)||L.filter(x=>x.split(",").length===4).length!==6||
  L.some(x=>x.split(",").length===4&&!exp.has(x)))throw Error("quartic census");
let count=0;
for(let i=0;i<miss.length;i++){
 const [a,b]=miss[i].map(s=>Array.from(s,Number));
 const U=new Set(Array.from({length:25},(_,k)=>key(add(a.map(x=>x*(k%5)%5),b,k/5|0))));
 for(let j=0;j<miss.length;j++)if(j!==i)
  for(const str of miss[j]){
   const r=Array.from(str,Number), seen=new Set(); let x=0;
   if(U.has(str))throw Error("shared repair direction");
   for(const v of V)if(!seen.has(key(v))){
    const L=Array.from({length:5},(_,t)=>key(add(v,r,t)));L.forEach(z=>seen.add(z));
    if(L.every(z=>!U.has(z)))x++;
   }
   if(x!==100)throw Error("line count");
   count+=25*100*x*10;
  }
}
if(count!==60000000)throw Error("population");
console.log(count);

```
