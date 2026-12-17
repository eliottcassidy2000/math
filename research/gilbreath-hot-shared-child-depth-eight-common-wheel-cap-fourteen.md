# The shared-child hot seam at depth eight

Extend [the depth-four hot seam](https://github.com/eliottcassidy2000/math/blob/26231d137191bf37d82cfbf2fb7869bc379d421f/research/gilbreath-shared-child-first-crossing-hot-dyadic-seam.md). An input is a positive half-gap word (a,g_1,...,g_8) of a potential odd-prime block. Compare two words sharing the exact suffix g. Both left rails first go odd and first meet at depth 8, at height 3. Their first cooling times (first height at most 1, or absent) must differ.

**Sharp common-wheel answer: maximum half-gap 14.** Exactly seven pairs attain it. In two, one rail never cools. One such pair starts at 4 or 10 and shares the suffix (14,12,10,14,6,4,14,1). The rails are (4,10,8,8,6,6,6,6,3) and (10,4,2,2,0,0,0,0,3). Replacing the common last input 1 by 7 gives the other never-cold minimizer. These are admissible templates, not actual consecutive-prime witnesses.

**Why the finite search is complete.** Both rails are even through depth 7. So are the right-child drivers of their first seven steps, and the eighth driver is odd. The parity stencil has last coefficient one at every depth; triangular inversion forces the first seven suffix inputs even, and the last odd. For each enumerated suffix we compute the drivers once, then enumerate the even initial values. At the meeting, the incoming heights must differ by exactly 6: they are the two points at distance 3 from the same driver. Earlier separations cannot be smaller because every absolute-value fold is nonexpanding. For the wheel, a union contains at most 19 distinct marked offsets (two ten-site words sharing 0), so primes through 19 suffice, with 2 automatic.

| Half-gap cap | Integer hot pairs | Individually admissible | Jointly admissible |
|---:|---:|---:|---:|
| 7 | 0 | 0 | 0 |
| 8 | 128 | 0 | 0 |
| 9 | 128 | 0 | 0 |
| 10 | 1129 | 28 | 0 |
| 11 | 1394 | 31 | 0 |
| 12 | 12238 | 176 | 0 |
| 13 | 14406 | 212 | 0 |
| 14 | 100668 | 641 | 7 |

A separate sieve of actual consecutive-prime windows with endpoint ≤100,000,000 and cap ≤24 found 291 distinct suffixes that had at least one eligible rail reaching 3, but no matching pair. This finite negative check has a different scope from the all-start common-wheel result. In particular, two actual blocks at unrelated starts need only be individually admissible (away from small-prime exceptions).

```js
const P=[3,5,7,11,13,17,19];
const offsets=g=>{let x=0;return [0,...g.map(a=>x+=2*a)]};
const adm=A=>P.every(p=>new Set(A.map(x=>x%p)).size<p);
function census(d,cap) {
 let total=0,ind=0,W=[],g=new Array(d);
 function f(j) {
   if(j<d){for(let z=j===d-1?1:2;z<=cap;z+=2){g[j]=z;f(j+1);}return;}
   const D=[]; let r=g.slice();
   while(r.length){D.push(r[0]);r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}
   if(D.at(-1)<3)return;
   const T=[];
   for(let a=2;a<=cap;a+=2){
     let v=a,first=-1,rail=[v];for(let i=0;i<d;i++){v=Math.abs(v-D[i]);rail.push(v);if(v<=1&&first<0)first=i+1;}
     if(v===3)T.push([a,first,rail]);
   }
   for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
     const [a,h,x]=T[i],[b,k,y]=T[j];
     if(h===k||x.slice(0,d).some((v,l)=>v===y[l]))continue;
     total++;const A=[a,...g],B=[b,...g],OA=offsets(A),OB=offsets(B);
     if(adm(OA)&&adm(OB))ind++;
     if(adm(OA.concat(OB)))W.push({A,B,x,y});
   }
 }
 f(0);return {total,ind,W};
}
const expected=[[7,0,0,0],[8,128,0,0],[9,128,0,0],[10,1129,28,0],
[11,1394,31,0],[12,12238,176,0],[13,14406,212,0],[14,100668,641,7]];
for(const [cap,a,b,c] of expected) {
  const r=census(8,cap);
  if(r.total!==a||r.ind!==b||r.W.length!==c)throw Error("cap="+cap);
}
```
