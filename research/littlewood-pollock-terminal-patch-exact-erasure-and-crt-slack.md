# One forced selector versus a robust symmetric terminal bank

Both the [two-rung right flush](https://github.com/eliottcassidy2000/math/blob/c15a96888527be9322f9ee4bc5f76d85a561aae6/research/pollock-cubic-ladder-second-discarded-right-flush-prescribed-tail.md) and the [three-rung symmetric patch](https://github.com/eliottcassidy2000/math/blob/16cdfed4a4e556e522eaf3069a407d80cd855c1c/research/pollock-symmetric-three-rung-patch-no-toggle-slot.md) clear a fixed terminal packet in the same cubic ladder without spending a new slot. They have very different erasure budgets. The first has a *forced* middle selector. The second has a growing bank, for which the exact CRT and erasure prices can be read from an integer square-root interval.

Write I_j=[C_j,C_j+L_j), E=C_(j+1), H=H_j, h=H_(j−1), g=H_(j−2), f=H_(j−3). Fix a packet of D terminal sites [E−D,E), where D is fixed. Assume the established usual large-rung conditions. F(x)=Ax³+Bx+C on an affine integer lattice, A>0; the centered cap indices remain on that lattice.

## Two rungs: middle selector h+2 is forced

Require the old interval I_(j−2) and the new selector H+1. A free choice k shifts the block start to E−W(k), where

    W(k)=F(g+1)+F(h+1)−F(k).

The packet fits exactly when D≤W(k)≤L_(j−2). At k=h+1, W=L_(j−2)+G_(j−2)>L_(j−2), so the block ends too early. At k=h+2, W=G_(j−2)−O(h)≍g², inside the interval for all large stages. At k=h+3, W=W(h+2)−q(h+2)<0, since q(h+2)≍h²≍g³. Monotonicity exhausts all k. Banning h+2 kills this pinned two-rung flush. This is not a statement about alternate choices of old interval or last selector.

## Three rungs: count the admissible reflected pairs

Use I_(j−3), keep H, and choose the two other indices h+1±u for an integer u≥1. Put M=L_(j−3), K=6A(h+1), and R=δ_j+G_(j−3)−δ_(j−1). The right endpoint of the shifted half-open interval is E+Ku²−R. Thus the complete packet fits precisely when

    R ≤ K u² ≤ R+M−D.

Write a=max(1,ceil sqrt(max(0,R)/K)), b=floor sqrt((R+M−D)/K). At large stages the roots are well defined, and every a≤u≤b has f<h+1−u<h+1+u<H. Different positive u have entirely disjoint pairs of intermediate indices. With the last selector and old block pinned, any t erased intermediate indices can therefore be tolerated iff t<b−a+1. Conversely one deletion per pair kills the entire bank. If the scale/register must also satisfy u≡r mod P, the exact budget is the count of this residue in [a,b] minus one. The worst over residues is floor((b−a+1)/P)−1: to support any residue after e erasures exactly b−a+1≥P(e+1) is needed. Erasing the common selector H is outside this relative statement and defeats every pair.

## Size of the bank

The ladder laws give M≍h^(4/3), K≍h, −O(h)≤R≤O(h^(3/2)). If R≥0, the length of the continuous root interval is

    (M−D) / [sqrt(K) (sqrt(R+M−D)+sqrt(R))].

If R<0 the left endpoint is bounded and the right root is ≍h^(1/6). Consequently the bank is always Ω(h^(1/12)) and O(h^(1/6)); it has order h^(1/12) whenever R≍h^(3/2), and order h^(1/6) when |R|=O(M). This does not assert either asymptotic regime occurs infinitely often for a named seed. It does show that the symmetric replacement tolerates simultaneous CRT marks and adversarial erasures with P(e+1)≤c h^(1/12), while the pinned two-rung replacement has no spare middle index. This concerns the marked terminal packet only, not deletion of arbitrary old seed indices or global seven-term Pollock.

## Replay

For the published illustrative octahedral seed, the stages 6 through 13 have respectively 2,2,6,11,24,281,3017,105152 reflected alternatives for a terminal packet of 45 integers. In all eight cases the two-rung family has exactly one middle selector. The integer checks below verify both endpoints and reject the first values outside the allowed intervals.

```js

const F=x=>(2n*x**3n+x)/3n,q=x=>2n*x*x+2n*x+1n;
function root(x){if(x<0n)throw Error("negative sqrt");let a=0n,b=1n;while(b*b<=x)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m*m<=x)a=m;else b=m;}return a;}
function cap(L){let a=0n,b=1n;while(q(b)<=L)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(q(m)<=L)a=m;else b=m;}return a+1n;}
const H=[8n],L=[444n],C=[41n],G=[F(9n)-444n],out=[],D=45n;
for(let j=1;j<=13;j++){
 H.push(cap(L[j-1]));C.push(C[j-1]+F(H[j-1]+1n));L.push(F(H[j])-G[j-1]);G.push(F(H[j]+1n)-L[j]);
 if(j<6)continue;
 const z=H[j],h=H[j-1],g=H[j-2],f=H[j-3],M=L[j-3],E=C[j]+F(z+1n);
 const delta=q(z)-L[j-1],r=delta+G[j-3]-(q(h)-L[j-2]),K=4n*(h+1n);
 const lo=r>0n?root((r-1n)/K)+1n:1n,hi=root((r+M-D)/K);
 const right=u=>C[j-3]+M+F(h+1n-u)+F(h+1n+u)+F(z);
 if(lo>hi||right(lo)<E||right(hi)-M>E-D||right(hi+1n)-M<=E-D||(lo>1n&&right(lo-1n)>=E)||h+1n-hi<=f||h+1n+hi>=z)throw Error("symmetric interval");
 const W=k=>F(g+1n)+F(h+1n)-F(k);
 if(W(h+1n)<=L[j-2]||W(h+2n)<D||W(h+2n)>L[j-2]||W(h+3n)>=0n)throw Error("flush uniqueness");
 out.push([j,String(lo),String(hi),String(hi-lo+1n)]);
}

console.log(out);
```
