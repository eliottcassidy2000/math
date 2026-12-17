# Exact ancestor path prices the first failure of a parity-only certificate

This addresses the actual prime-2 leading column via the [normalized gap array](https://arxiv.org/html/2607.08712v1#S1). It is a failure of a proposed proof bound, not a failure of Gilbreath's conjecture.

For any directed ancestry path ending at a cell, start at its top-row value and subtract the value of the *unused sibling* at each step. The largest path score is **exactly** the cell value. Indeed a cell |x−y| is max(x−y,y−x). Induction evaluates the same maximum over all possible paths; taking the larger actual parent at every step gives an attaining path. This is an exact max-plus identity even though the tolls come from the same nonlinear array.

Consequently one may replace any toll by a trusted lower bound and still get a rigorous upper bound on the lead. In particular, using only its parity gives a directed path bound with edge costs 0 or 1. The cost is literally a parity change: the sibling bit is the XOR of parent and child. For arbitrary partial integer reads, the rest of the bound is the same linear-size dynamic program per finite triangle.

## Actual obstruction and the four-read repair

On the real normalized gaps from 3, the parity-only bound first fails to certify the leading cell at final prime **281**. The actual normalized apex is 0, but parity tolls give the upper bound 2. The four disjoint dangerous paths below the read proof all start at the same normalized gap 4, from 139→149, and pay just two parity units. They share early stretches, but their sets of *unpaid integer tolls* are disjoint.

Four exact cell values suffice to make the bound 0. Zero-based address is (depth, column); all four values are 2:

    (1,33), (2,32), (4,31), (5,30).

Four are necessary in this model. Any successful bank must touch every dangerous path at a cell whose integer value is greater than its parity. The replay gives four paths with pairwise disjoint such cell sets, so three individual reads cannot do it. This is a matching lower/upper certificate, not an exhaustive search over read banks. The same reasoning at any apex whose parity-only estimate is 2 or 3 makes the extra-value selection a hitting problem for dangerous paths, since each nontrivial exact read reduces its path score by at least two.

For context, this is a different direction from the [rooted suffix-mass criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md): arbitrary ancestry paths, not just one fixed right edge, determine the tight lead. It explains a concrete limitation of reducing all integer tolls to one parity digit. The unresolved step is to find a uniform analytic lower bound on the integer tolls along paths that can reach the prime-2 boundary.

## Exact replay on the complete prefix through 281

```js
const S=new Uint8Array(282),p=[];for(let x=2;x*x<=281;x++)if(!S[x])for(let j=x*x;j<=281;j+=x)S[j]=1;for(let x=3;x<=281;x+=2)if(!S[x])p.push(x);
const g=p.slice(1).map((x,i)=>(x-p[i])/2-1), W=[g];
while(W.at(-1).length>1){const a=W.at(-1);W.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])));}
function bound(read,checkFirst=false){const B=g.slice();for(let r=0;r<W.length-1;r++){
 const a=W[r], h=j=>read.has(r*64+j)?a[j]:a[j]&1;
 for(let j=0;j<a.length-1;j++)B[j]=Math.max(B[j]-h(j+1),B[j+1]-h(j));
 if(checkFirst&&r<56&&B[0]>1)throw Error("earlier failure");
}return B[0];}
if(bound(new Set(),true)!==2||W.at(-1)[0]!==0)throw Error("base");
const paths=["111101011111110100100010111000110010010100100110111100011","111101011111110100100010111000110010010100100110111110100","111101011111110100100010111000110010010100100110111001110","111101011111110100100010111000110010010100100110111110001"];
const used=new Set();
for(const word of paths){let j=0,toll=0;[...word].forEach((bit,k)=>{
 const r=56-k,q=j+1-Number(bit),a=W[r][q];toll+=a&1;
 if(a>1){const id=r*64+q;if(used.has(id))throw Error("overlap");used.add(id);}
 j+=Number(bit);
 });if(j!==32||g[j]-toll!==2)throw Error("dangerous path");
}
const checks=[[1,33,2],[2,32,2],[4,31,2],[5,30,2]];
if(checks.some(([r,j,v])=>W[r][j]!==v)||bound(new Set(checks.map(([r,j])=>r*64+j)))!==0)throw Error("sidecar");
```
