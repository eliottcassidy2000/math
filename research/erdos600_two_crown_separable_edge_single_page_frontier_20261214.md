# The edge / single-page frontier of separable two-crown repairs

In the local cap-two repair on three 16-site fibers, compare the reported nonseparable 319-edge mask (95 single-page edges) with products of two masks on the three four-site fibers. **Every legal product with more than 288 edges has one cap-one factor. Its edge count is a multiple of nine. At 324 edges its single-page count is zero.** These statements hold even if the factors are not required to embed in their four-site crowns.

| product edges | largest single-page count, arbitrary factors | largest single-page count, both factors submasks of crowns |
|---:|---:|---:|
| 297 | 162 | 108 |
| 306 | 72 | 72 |
| 315 | 36 | 36 |
| 324 | 0 | 0 |

There are no other attainable edge counts above 288 for products. Thus the 319/95 witness is not only outside the separable class by its edge count: no separable product simultaneously attains at least 319 edges and a positive single-page count. This is a local obstruction to one template, not an unrestricted Erdős #600 comparison. The active order-62 comparison is unaffected.

## Why the factor page caps are blockwise

Label the three shores \(A,B,C\). For a factor mask \(K\), write \(e_i(K),s_i(K)\) for its edge and single-page counts in the three pair blocks, and \(b_i(K)\) for its largest edge codegree in that block. In the coordinatewise product, each edge and each common neighbor is a pair of the corresponding data from the two factors. In particular,
\[
 E=\sum_i e_i(K)e_i(L),\qquad E_1=\sum_i s_i(K)s_i(L),\qquad
 b_i(K\times L)=b_i(K)b_i(L).
\]
For a nonempty legal product both factors have triangles, so every block is nonempty; zero-page factor edges are impossible. The largest block codes therefore lie in \(\{1,2\}\) and the sets of doubled blocks are disjoint. One only has to try complementary upper cap vectors (assigning an unused doubling freedom to either side). Up to permuting the shores and swapping factors, there are two cases: \((1,1,1)\) against \((2,2,2)\), and \((2,2,1)\) against \((1,1,2)\).

The mixed-cap case has exact maximum 288 (it can have 144 single-page edges at this maximum under those prescribed caps). This is the finite rectangle test below. In the pure case the cap-one factor has equal pair-block counts, each equal to its number \(t\) of triangles. The [sharp one-page four-fiber comparison](https://github.com/eliottcassidy2000/each-problem/blob/77795c79d129248e406c783b9f4f328083c4a960/erdos-600/four-fiber-one-page-sharp-comparison.md) gives \(t\le9\). The [sharp crown theorem](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) bounds the other factor by 36 edges. Thus \(t\le8\) gives at most 288, and any larger score is nine times the second factor edge count. For sizes 33, 34, 35, 36 that factor's maximum single-page counts are exactly 18, 8, 4, 0 by the rectangle scan.

## The additional crown-containment constraint has a direct proof

A four-site crown has 36 edges, all with two pages, hence 24 triangles. Delete \(d\) edges to get a legal submask, losing \(k\) distinct triangles. Each deleted edge kills at most two triangles, so \(k\le2d\). Its number of single-page edges is
\[
 2(36-d)-3(24-k)=3k-2d\le4d.
\]
For \(0\le d\le3\), delete \(d\) edges of an off-diagonal matching in one pair block. No two deletions kill the same triangle, since the triangle meets that block just once, and no retained edge loses both pages (the deleted edges have distinct endpoints in each shore). Thus \(4d\) is sharp. An optimal 27-edge cap-one factor can be contained in a crown: in the replay's coordinate ordering its \(B\!-\!C\) mask is 51863, its \(A\)-spoke row masks are \((14,7),(3,10),(5,12),(9,9)\), and the simultaneous missing-label assignments to \(B,C\) given \(A\)'s labels \(0,1,2,3\) are \((0,2,3,1)\) and \((3,0,1,2)\). This supplies each bound in the third column of the table.

## Exhaustive rectangle replay

For a fixed \(B\!-\!C\) mask \(F\), each \(A\)-vertex specifies two neighborhood sets. Their rectangle in \(F\) gives the page counts at its spokes; reject any nonempty selected row or column having the wrong degree. The four \(A\)-vertices can be sorted by their choices, so selecting a multiset of four allowed rectangles is exhaustive. Every edge of \(F\) must be covered by at least one rectangle and at most the locally assigned cap. Counting the edges covered once gives the single-page count of the final block. Canonicalizing \(F\) uses all permutations of the columns and sorted rows; it only removes equivalent cases. Within a fixed edge-count vector, dropping a coordinatewise dominated single-page vector cannot remove a maximal product because all the other factor's counts are nonnegative.

```js

function factor(lim){
 const n=4,U=65535;const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 function perm(A){if(A.length===4)return [A];return [0,1,2,3].flatMap(x=>A.includes(x)?[]:perm([...A,x]));}
 const maps=perm([]).map(p=>Array.from({length:16},(_,x)=>p.reduce((s,i,j)=>s|((x>>i&1)<<j),0)));
 function canon(F){
  const R=[F&15,F>>4&15,F>>8&15,F>>12&15];
  if(R.some((x,j)=>j&&x<R[j-1]))return false;
  return maps.every(m=>R.map(r=>m[r]).sort((a,b)=>a-b).reduce((s,x,i)=>s|(x<<(4*i)),0)>=F);
 }
 const out=new Map();
 for(let F=1;F<=U;F++)if(canon(F)){
  const opt=[[0,0,0,0,0,0,0]],E=pc(F);
  for(let b=1;b<16;b++)for(let c=1;c<16;c++){
   let X=0,z=0,t=0,ok=true,C=[0,0,0,0];
   for(let i=0;i<4;i++)if(b>>i&1){
    const u=(F>>(4*i)&15)&c,v=pc(u);
    if(v<1||v>lim[0]){ok=false;break;}
    if(v===1)z++;
    X|=u<<(4*i);for(let j=0;j<4;j++)C[j]+=(u>>j)&1;
   }
   if(!ok)continue;
   for(let j=0;j<4;j++)if(c>>j&1){
    if(C[j]<1||C[j]>lim[1]){ok=false;break;}
    if(C[j]===1)t++;
   }
   if(ok)opt.push([X,pc(b),pc(c),z,t,b,c]);
  }
  if((opt.reduce((v,x)=>v|x[0],0))!==F)continue;
  opt.sort((a,b)=>pc(b[0])-pc(a[0]));
  function rec(start,k,S,D,L,R,sL,sR,W){
   if(!k){
    if(S!==F)return;
    const abc=[L,R,E],single=[sL,sR,E-pc(D)],key=abc.join();
    if(!out.has(key))out.set(key,[]);
    const list=out.get(key);
    if(list.some(w=>w.single.every((v,i)=>v>=single[i])))return;
    out.set(key,list.filter(w=>!single.every((v,i)=>v>=w.single[i])).concat([{abc,single,F,W}]));
    return;
   }
   for(let o=start;o<opt.length;o++){
    const [X,l,r,sl,sr,b,c]=opt[o];
    if(pc(F&~S)>k*pc(X))break;
    if(X&(lim[2]===1?S:D))continue;
    rec(o,k-1,S|X,D|(X&S),L+l,R+r,sL+sl,sR+sr,[...W,[b,c]]);
   }
  }
  rec(0,4,0,0,0,0,0,0,[]);
 }
 return [...out.values()].flat();
}
function run(){
 const E=[];for(const a of [1,2])for(const b of [1,2])for(const c of [1,2]){
  if(a<b||b<c)continue;
  const A=[a,b,c],B=A.map(x=>3-x);
  const as=factor(A),bs=factor(B);
  let best=[-1,-1],I=null;
  for(const u of as)for(const v of bs){
   const e=u.abc.reduce((x,k,i)=>x+k*v.abc[i],0),s=u.single.reduce((x,k,i)=>x+k*v.single[i],0);
   if(e>best[0]||e===best[0]&&s>best[1]){best=[e,s];I=[u,v];}
  }
  E.push({A,B,counts:[as.length,bs.length],best,I});
 }
 return E;
}
const A0=factor([1,1,1]), A1=factor([2,2,2]);
const B0=factor([2,2,1]), B1=factor([1,1,2]);
function scores(A,B){
 const best={};for(const u of A)for(const v of B){
  const e=u.abc.reduce((s,x,i)=>s+x*v.abc[i],0);
  const a=u.single.reduce((s,x,i)=>s+x*v.single[i],0);
  best[e]=Math.max(best[e]??-1,a);
 }
 return best;
}
const pure=scores(A0,A1),mix=scores(B0,B1);
if(Math.max(...Object.keys(mix).map(Number))!==288||mix[288]!==144)throw Error("mixed cap");
const high=Object.entries(pure).filter(([e])=>Number(e)>288);
if(JSON.stringify(high)!==JSON.stringify([["297",162],["306",72],["315",36],["324",0]]))
 throw Error("pure frontier");
```
