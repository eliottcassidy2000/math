# Two clock punctures complete to perfect codes by XORs, but not by physical digits

[Kaczynski's Walsh test](kaczynski_clock_small_all_error_fixed_and_adaptive_ladder_20261212.md) leaves open whether a fixed bank of 15 physical digits corrects one error at half-length 16. The packing target is exactly a binary 15-bit radius-one perfect code on 2,048 words, as in [Hamming's original construction](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x).

Here are two exact clock projections of length 13, including Kaczynski's dead end. **Neither has any physical fourteenth coordinate** consistent with perfect correction, yet **both extend to perfect codes by appending two XORs of their existing digits**. The completed codes have affine ranks 12 and 11 respectively. This separates the intrinsic geometry of the projected word set from the available clock observers; in particular it does not give a physical 15-bank.

## Sparse graph dictionary

Let R be the projected word set after retaining k coordinates of a perfect code, for k=13 or 14. Projection is injective because minimum distance three is greater than the number of deleted coordinates. The indicator f of R has Walsh support only at weights 0 and 8. For the adjacency matrix A of the k-cube the Walsh eigenvalues are k-2w at weight w. Therefore

    A f = 2^(15-k) 1 - (16-k) f.

For k=14 this says R is independent and every exterior vertex has exactly two neighbors in R. Form the graph on R joining pairs at cube distance two. A final bit gives a perfect code **if and only if** it properly two-colors this graph: in each missing fiber the two neighboring words have to cover the two different bit values. In particular abstract completion is exactly bipartiteness and all colorings are determined up to reversing each connected component.

For k=13 the induced graph on R is a matching and every exterior vertex has four neighbors in R. Appending two bits gives a perfect code **if and only if** the labels at matching endpoints are bitwise complements and the four labels around every exterior vertex are all different. Inside R the word there covers three of the four points in its fiber; its matched partner covers the fourth. Outside R each of the four neighbors covers exactly one point. This proves both directions directly from disjoint-ball coverage.

For one candidate bit, let epsilon be its sign on R and zero outside. The exact test for a first extension that retains the necessary Walsh condition is

    A epsilon = -epsilon

on the 13-cube: opposite signs on match edges and a 2+2 split on exterior quartets. A second sign epsilon' must satisfy the same test, and their pointwise product, extended by zero, must satisfy A(epsilon epsilon')=epsilon epsilon'. Equivalently the two individual signs lie at Walsh weight seven and their product at weight six. The neighborhood version tests any physical candidate by local sums, without checking all subsets of coordinates.

## Exact completions with a different observer

If epsilon(x)=(-1)^(dot(g,x)) on R, its Walsh support is just the support of f shifted by g (XOR). Thus XOR completions reduce to an exact mask search on the k-cube. Positions are zero-based and numbered by 16(e-1)+j for exponent e and digit j. The parity masks are indexed in the listed position order, first position at the low bit.

    13 positions                                 parity masks   options / compatible pairs    affine rank
    16 47 8 144 116 42 306 374 372 44 52 6 14      1639, 1462     60 / 576                      12
    207 13 82 211 52 80 4 46 339 47 146 172 144    727, 379       216 / 6912                    11

Options count masks passing the single-extension test, and pairs count unordered distinct masks whose XOR passes the weight-six test. Complementing a parity bit does not affect any count here; we count masks, not affine offsets. The affine ranks follow from the number of full-magnitude Walsh coefficients, which counts the affine span's annihilator. Appending a parity does not change affine rank. Thus the first completed perfect code is nonlinear and the second an affine Hamming code. In each case the literal 32,768 received words are covered exactly once.

The XORs are hypothetical observers: computing them locally from corrupted physical reads does not create two independent protected observations. For both prefixes all 512 physical positions were tested (skipping the 13 already read) and none can be added. This establishes a specific observer obstruction, not a global no-15 result. The physical gap remains 15 versus 16.

## Exact replay

```js
const packetWords=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const W=[];
for(let e=1;e<32;e+=2)W.push(packetWords(16,e));
const get=(j,i)=>Number(W[j>>>5][i][j&31]);
const pc=n=>{n-=n>>>1&0x55555555;n=(n&0x33333333)+(n>>>2&0x33333333);return ((n+(n>>>4)&0xf0f0f0f)*0x1010101)>>>24;};
function check(P,g,h,inventory,pairs,fullRank){
 const card=[],where=new Int16Array(8192).fill(-1);
 for(let i=0;i<2048;i++){
  const u=P.reduce((s,j,k)=>s|(get(j,i)<<k),0);
  if(where[u]>=0)throw Error("noninjective puncture");
  where[u]=i;card.push(u);
 }
 const match=[],quad=[];
 for(let x=0;x<8192;x++){
  const nei=Array.from({length:13},(_,j)=>where[x^(1<<j)]).filter(y=>y>=0);
  if(where[x]>=0){
   if(nei.length!==1)throw Error("bad matching");
   if(where[x]<nei[0])match.push([where[x],nei[0]]);
  }else {
   if(nei.length!==4)throw Error("bad quartet");
   quad.push(nei);
  }
 }
 if(match.length!==1024||quad.length!==6144)throw Error("partition");
 for(let j=0;j<512;j++){
  if(P.includes(j))continue;
  const ok=match.every(([x,y])=>get(j,x)!==get(j,y))&&
     quad.every(q=>q.reduce((s,x)=>s+get(j,x),0)===2);
  if(ok)throw Error("physical completion");
 }
 let F=Int32Array.from(where,j=>+(j>=0));
 for(let b=1;b<F.length;b*=2)for(let j=0;j<F.length;j+=2*b)
  for(let k=j;k<j+b;k++){const x=F[k],y=F[k+b];F[k]=x+y;F[k+b]=x-y;}
 const S=Array.from(F).flatMap((x,i)=>x?[i]:[]);
 const L=Array.from(F,(_,j)=>j).filter(j=>S.every(i=>pc(i^j)===7));
 let m=0;
 for(let j=0;j<L.length;j++)for(let i=0;i<j;i++)if(S.every(k=>pc(k^L[i]^L[j])===6))m++;
 const rank=13-Math.log2(S.filter(i=>Math.abs(F[i])===2048).length);
 if(L.length!==inventory||m!==pairs||rank!==fullRank||!L.includes(g)||!L.includes(h)||!S.every(k=>pc(k^g^h)===6))
    throw Error("Walsh and rank");
 const ball=new Uint8Array(32768);
 for(const x of card) {
  const y=x|((pc(x&g)&1)<<13)|((pc(x&h)&1)<<14);
  ball[y]++;
  for(let j=0;j<15;j++)ball[y^(1<<j)]++;
 }
 if(ball.some(x=>x!==1))throw Error("perfect balls");
 console.log({g,h,inventory,pairs,rank,coverage:ball.length});
}
check([16,47,8,144,116,42,306,374,372,44,52,6,14],1639,1462,60,576,12);
check([207,13,82,211,52,80,4,46,339,47,146,172,144],727,379,216,6912,11);
```
