# Three fresh losses in the quaternary elliptic-quadric report bank

Extend [the even-field pair theorem](https://github.com/eliottcassidy2000/math/blob/439397f3482aeddfb2ea24cad598fb73a6e79fc7/research/gilbreath-elliptic-quadric-even-field-fresh-repair_20261215.md) from two losses to three at q=4. This is a finite projective report-bank calculation, analogous to [Hadamard's ternary three-loss census](https://github.com/eliottcassidy2000/abstract-structures/blob/ffb3c5528240c16fe6ed61894792617e2d0ec888/abstract-concepts/gilbreath-ternary-line-bank-two-plane-rigidity-and-unavailable-views.md#fresh-repair-of-a-fixed-optimal-bank-a-graph-on-the-omitted-quadric). It is not an assertion about the line kernels realizable by actual prime rows.

Use all 68 points of PG(3,4) outside the 17-point elliptic quadric Q, and require three reported points on each line. Lose three outside points. Repair may query only points of Q. Write E, S, T for exterior, secant and tangent joining lines, respectively. The counted triples are unordered and all three lost sites are different.

| multiset of their three joining lines | number of noncollinear triples | minimum fresh reads |
|---|---:|---:|
| EEE | 9,520 | 8 |
| EES | 8,160 | 8 |
| EET | 12,240 | 9 |
| ETT | 4,080 | 9 |
| ESS | 4,080 | 10 |
| EST | 8,160 | 10 |
| STT | 2,040 | 10 |

Thus the joining-line types still determine the cost, even though not the full orbit. For instance the exterior-only row includes triples spanning a tangent plane and triples spanning a secant plane; both cost eight. The overall histogram is **17,680 at eight, 16,320 at nine, 14,280 at ten**. The 1,836 collinear triples have no repair, since a line has five points and loses three. As an independent count of impossible masks there are 136 secants, 85 tangents, and 136 exterior lines, giving 136·binom(3,3)+85·binom(4,3)+136·binom(5,3)=1,836. Summing the histogram and impossible masks gives binom(68,3)=50,116.

## Exact constraint and independent geometry checks

A noncollinear triple has at most two losses on a line. The quadric contributes at most two omitted points to any line. On a line with two losses force every quadric point (the line must retain exactly its other three points); on a secant with one loss require one endpoint. All other lines already pass. For each loss P, the matching of the secants through P is read from the symmetry v↦v+B(v,P)P, using representatives normalized by Q(P)=1. After removing forced vertices solve ordinary minimum vertex cover for the remaining union of the three matchings. The recurrence is exact: either include a chosen vertex or include all its neighbors. Use the known matching count d=6 per outside center as a consistency check. In the coordinates below, B=0 is tangent; B=1 is secant and the other two nonzero B values are exterior, by checking the zeroes of x²+Bxy+y² over F₄. The hyperplane type is additionally recovered from its polar radical, spanned by B(P₂,P₃)P₁+B(P₁,P₃)P₂+B(P₁,P₂)P₃. It is tangent iff that vector has quadratic value zero. No use of a group-transitivity assumption is needed for the census.

## Replay

Field elements 0,1,2,3 are 0,1,ω,1+ω with ω²+ω+1=0. Set Q(a,b,c,d)=ab+c²+cd+ωd². The first hyperbolic pair and the anisotropic latter plane give elliptic type. Integer IDs pack the four coordinates in successive two-bit slots. The replay checks all 50,116 masks using exact integers.

```js
function census() {
 const mul=(a,b)=>{let v=0;for(;b;b>>=1){if(b&1)v^=a;a<<=1;if(a&4)a^=7;}return v;};
 const sm=Array.from({length:4},(_,a)=>Array.from({length:256},(_,v)=>[0,2,4,6].reduce((z,k)=>z|(mul(a,v>>k&3)<<k),0)));
 const pix=Array.from({length:256},(_,v)=>{const a=v&3,b=v>>2&3,c=v>>4&3,d=v>>6;return mul(a,b)^mul(c,c)^mul(c,d)^mul(2,mul(d,d));});
 const pol=(v,w)=>pix[v^w]^pix[v]^pix[w];const Q=[], E=[];
 for(let v=1;v<256;v++){const ls=31-Math.clz32(v&-v);if((v>>(ls&~1)&3)!==1)continue;const t=pix[v];if(t)E.push(sm[t][v]);else Q.push(v);}
 const index=new Map();for(let i=0;i<Q.length;i++)for(let a=1;a<4;a++)index.set(sm[a][Q[i]],i);
 const adj=E.map(p=>Q.map((v,i)=>{const j=index.get(v^sm[pol(v,p)][p]);if(j===undefined)throw Error("wrong symmetry");return i===j?0:1<<j;}));
 const lines=E.map((p,i)=>E.map((s,j)=>{if(i===j)return null;const set=new Set();for(let a=0;a<4;a++)for(let b=0;b<4;b++)set.add(sm[a][p]^sm[b][s]);let force=0;Q.forEach((v,t)=>{if(set.has(v))force|=1<<t;});return {set,force,b:pol(p,s)};}));
 function cnt(x){let c=0;while(x){x&=x-1;c++;}return c;}
 function cover(mask,A){
  let v=-1,D=0,num=0;
  for(let x=mask;x;x&=x-1){const i=31-Math.clz32(x&-x),d=cnt(A[i]&mask);num+=(d>0);if(d>D){D=d;v=i;}}
  if(!D)return 0;if(D===1)return num/2;
  const bit=1<<v, C=A[v]&mask;
  return Math.min(1+cover(mask^bit,A),D+cover(mask&~C&~bit,A));
 }
 const A=new Int32Array(Q.length),ALL=(1<<Q.length)-1,hist={},groups={},examples={};let col=0;
 const kind=b=>b===0?"T":b===1?"S":"E";
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++){
  const x=lines[i][j],y=lines[i][k],z=lines[j][k];if(x.set.has(E[k])){col++;continue;}
  const f=x.force|y.force|z.force;for(let d=0;d<Q.length;d++)A[d]=adj[i][d]|adj[j][d]|adj[k][d];
  const val=cnt(f)+cover(ALL&~f,A);hist[val]=(hist[val]??0)+1;
  const B=[x.b,y.b,z.b],types=B.map(kind).sort().join("");
  const rad=sm[z.b][E[i]]^sm[y.b][E[j]]^sm[x.b][E[k]];
  const plane=pix[rad]?5:1;
  const bs=B.sort().join(""),bt=B.map(b=>mul(b,b)).sort().join("");
  const key=types+"/"+plane+"/"+(bs<bt?bs:bt);
  (groups[key]??={})[val]=(groups[key][val]??0)+1;
  (examples[types+"/"+plane]??={})[val]??=[E[i],E[j],E[k],bs];
 }
 return {iso:Q.length,ext:E.length,col,hist,groups,examples};
}
const result=census();
const expected={"8":17680,"9":16320,"10":14280};
if(result.iso!==17||result.ext!==68||result.col!==1836||
JSON.stringify(result.hist)!==JSON.stringify(expected))throw result;
console.log(result);
```
