# Four-gap sign twins: the exact chamber and an actual mod-10 span of 84

**FINITE-EXACT chamber classification and consecutive-prime witnesses.** The [mod-30 prime twins at span 206](https://github.com/eliottcassidy2000/each-problem/commit/adc02ee4df94d2eb413f5f29303cf342cc0cfd0a) suggested looking beyond a span cutoff. Here a four-gap full-sign twin means identical gap multiset, identical unique maximum position and identical whole sign word, including zero comparisons, but unequal final magnitudes.

**Classification.** For positive real gaps, every such twin, up to reversing both words or swapping the two words, is
```
(a,b,c,d) and (d,b,c,a),  a<d,  b-d>c-b>d-a .
```
The common sign word is `++- / -+ / +`. Conversely those inequalities give exactly this collision, with heights `(c-b)-(d-a)` and `(c-b)+(d-a)`. Thus the endpoint exchange is forced; it is not merely one small example.

**New sharp mod-10 actual-prime twins.** The windows starting **4,215,317** and **12,673,567** have consecutive-prime gaps (2,28,42,12) and (12,28,42,2). Both give the ordered prime residues (7,9,7,9,1) mod 10 and the same sign word above. Their heights are **4 and 24**, and the span **84** is minimum. This sharpens the [previous actual span 86 and the wheel-only lower bound 78](https://github.com/eliottcassidy2000/math/blob/420e45730e64c5edabdb5a80d64f74c84555fddf/research/heraclitus_gilbreath_shortest_complete_sign_wheel_twins_20261215.md). Trial division checks every label in both intervals. No claim is made about the first occurrence in the primes.

## Exact chamber certificate

Subtract the smallest gap from all gaps. This does not affect any folds or signs. Sort the gaps and use successive increments α,β,γ, with α,β≥0 and γ>0 by uniqueness of the maximum. Enumerate the four zero/positive cases for α and β and the 24 orderings of the four ranks. In each case the three first signs are already fixed by ranks. For a pair at the same maximum slot, enumerate the remaining three common signs, pulling each fold back to a linear form in (α,β,γ). Also require a strict inequality of final heights in either direction. These are homogeneous linear conditions; replace every strict positive comparison by ≥1, which preserves feasibility by scaling. The nonnegative orthant makes the feasible region pointed. If it is nonempty, minimizing the coordinate sum produces a compact face with a vertex determined by three active independent boundaries, even when equalities are present. Cramer's rule therefore gives an exact feasibility test. The replay checks 208 nontrivial chamber pairs and finds just the two reversal-related endpoint exchanges. The direct three folded rows give the inequalities and heights above.

## A closed small-prime minimum for every residue modulus

Let m be the least positive even multiple of the observing modulus. With odd prime labels, the border separation h=d−a must be a positive multiple of m. If one magnitude is at most four and the other exceeds four, the sign word forces `s=(c-b)-h` to be 2 or 4. Positivity and the strict chamber inequality give
```
d=a+h, b=a+2h+s+2+v, c=b+h+s,  a positive even, v nonnegative even.
span = 6h+4a+3s+4+2v.
```
Require each offset pattern to avoid covering every residue at both 3 and 5. If a prime divides the observing modulus, the two patterns have identical forbidden classes and can choose the same starting phase there. At primes at least 7, a five-label pattern cannot cover all classes; the remaining observing-prime phases can be assigned by CRT. Thus no further prime-tuple admissibility constraints intervene, although actual consecutivity is a separate issue.

The minimum correction to 6h is **24** if 3 does not divide h; it is **32** if h≡12 (mod 30); it is **26** otherwise. The respective unique triples (a,s,v) are (2,4,0), (2,4,4), (2,2,4), up to the reversals already specified. The mod-30 branch agrees with the [separate endpoint-swap proof](https://github.com/eliottcassidy2000/math/blob/67e200cfe0e435ef984ca1e3cc511b8505ba9bc2/research/gilbreath_mod30_endpoint_swap_linear_span_family.md). The arithmetic verification need only check correction at most 32 and h mod 30. Since corrections differ by at most 8 and increasing h by m costs at least 12, take h=m. Modulus 10 therefore needs span ≥84 even before requiring actual prime realizations; modulus 30 recovers 206. A window involving the prime 2 cannot have a distinct consecutive-prime twin with the same gap bag because that bag contains an odd gap. The windows starting at 3 or 5 have no unequal gaps congruent mod 10, so the actual mod-10 minimum is not evaded by small primes.

None of these local collisions determines the leading-one wall. They specify exactly which additional oriented border contrast the sign/residue model has dropped.

## Standalone Node replay

```js
const R=[[0,0,0],[1,0,0],[1,1,0],[1,1,1]];
const S=[-1,0,1], sub=(x,y)=>x.map((v,i)=>v-y[i]),mul=(x,k)=>x.map(v=>v*k),dot=(x,y)=>x.reduce((u,v,i)=>u+v*y[i],0);
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
function feasible(C) {
 // Each constraint is [vector, right side], with >=.
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let k=j+1;k<C.length;k++){
  const K=[C[i],C[j],C[k]],M=K.map(x=>x[0]),r=K.map(x=>x[1]),d=det(...M);
  if(!d)continue;
  const y=[0,1,2].map(c=>Math.sign(d)*det(...M.map((a,i)=>a.map((x,j)=>j===c?r[i]:x))));
  if(C.every(([u,v])=>dot(u,y)>=v*Math.abs(d)))return true;
 }
 return false;
}
function perm(x){return x.length?x.flatMap((a,i)=>perm(x.filter((_,j)=>j!==i)).map(v=>[a,...v])):[[]];}
const P=perm([0,1,2,3]),neg=x=>mul(x,-1);
function folded(p,signs){
 let C=[],row=p.map(i=>R[i]),i=0;
 while(row.length>1)row=row.slice(1).map((a,j)=>{
  const v=sub(a,row[j]),s=signs[i++];
  if(!s){C.push([v,0],[neg(v),0]);return [0,0,0];}
  C.push([mul(v,s),1]);return mul(v,s);
 });
 return [row[0],C];
}
let checked=0,accepted=0;
for(const a of [0,1])for(const b of [0,1]){
 const w=[a,b,1],same=(p,q)=>dot(sub(R[p],R[q]),w)===0;
 const initial=p=>p.slice(1).map((x,i)=>Math.sign(dot(sub(R[x],R[p[i]]),w)));
 const base=R.slice(1).map((r,i)=>[sub(r,R[i]),w[i]]);
 for(let i=0;i<2;i++)if(!w[i])base.push([sub(R[i],R[i+1]),0]);
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const p=P[i],q=P[j],f=initial(p);
  if(p.indexOf(3)!==q.indexOf(3)||String(f)!==String(initial(q))||p.every((v,i)=>same(v,q[i])))continue;
  for(const x of S)for(const y of S)for(const z of S){
   const s=[...f,x,y,z], [h,A]=folded(p,s),[k,B]=folded(q,s),d=sub(h,k);
   if(!d.some(Boolean))continue;
   checked++;
   if(!feasible([...base,...A,...B,[d,1]])&&!feasible([...base,...A,...B,[neg(d),1]]))continue;
   accepted++;
   if(!same(p[0],q[3])||!same(p[3],q[0])||!same(p[1],q[1])||!same(p[2],q[2])||
     !["1,1,-1,-1,1,1","1,-1,-1,-1,1,-1"].includes(String(s)))throw Error(JSON.stringify({w,p,q,s}));
  }
 }
}
console.log({checked,accepted});

if(checked!==208||accepted!==2)throw Error("chamber count");
const sample=[[4215317,[0,2,30,72,84],4],[12673567,[0,12,40,82,84],24]];
function prime(n){
 if(n<2||n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
for(const [p,offset,height] of sample){
 const got=Array.from({length:85},(_,i)=>i).filter(i=>prime(p+i));
 if(String(got)!==String(offset)||String(got.map(i=>(p+i)%10))!=="7,9,7,9,1")throw Error("prime replay");
 let g=got.slice(1).map((x,i)=>x-got[i]),sig=[];
 while(g.length>1){const t=g.slice(1).map((x,i)=>x-g[i]);sig.push(t.map(x=>x>0?"+":x<0?"-":"0").join(""));g=t.map(Math.abs);}
 if(g[0]!==height||sig.join("/")!=="++-/-+/+")throw Error("fold");
}
const offsets=g=>g.reduce((r,x)=>(r.push(r.at(-1)+x),r),[0]);
const phase=(g,p)=>Array.from({length:p},(_,i)=>i).some(i=>offsets(g).every(x=>(x+i)%p!==0));
let table=[];
for(let r=0;r<30;r+=2){
 const h=30+r;let min=Infinity,c=[];
 for(let a=2;a<=6;a+=2)for(const s of [2,4])for(let v=0;4*a+3*s+4+2*v<=32;v+=2){
  const b=a+2*h+s+2+v,g=[a,b,b+h+s,a+h],reverseEnds=[g[3],g[1],g[2],g[0]],t=4*a+3*s+4+2*v;
  if(![3,5].every(p=>phase(g,p)&&phase(reverseEnds,p)))continue;
  if(t<min){c=[];min=t;}if(t===min)c.push([a,s,v]);
 }
 const want=r%6?24:r===12?32:26, wc=want===24?[2,4,0]:want===26?[2,2,4]:[2,4,4];
 if(min!==want||String(c)!==String(wc)||c.length!==1)throw Error([r,min,c]);
 table.push([r,min]);
}
console.log(table);
```
