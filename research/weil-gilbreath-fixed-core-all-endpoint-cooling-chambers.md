# Complete endpoint chambers of the hot/cold Euler cut

[Littlewood's actual consecutive-prime pair](https://github.com/eliottcassidy2000/math/blob/551738f1659fcb9806286eb154a835cfae2b915b/research/littlewood-gilbreath-full-euler-cyclic-cut-hot-apex.md) has a common 38-gap core and a shared endpoint half-gap of 8, attached on different sides. The [initial chamber](https://github.com/eliottcassidy2000/math/blob/b786cc5bca6c4ee6ec4b773546472c5b2156ab87/research/littlewood-gilbreath-euler-cut-extreme-fold-chamber.md) describes the resulting left/right apex functions A(x), B(x) through x=42. Beyond that chamber, the right cut sometimes cools too, but it never beats the left cut for the same endpoint height.

**Every nonnegative integer x.** The left cut eventually has a binary row precisely for
```
[0,167] ∪ [169,173] ∪ [175,193] ∪ [195,201] ∪ [203,205].
```
The right cut eventually has a binary row precisely for
```
[53,55] ∪ {57} ∪ [59,69] ∪ {71} ∪ [73,75].
```
These 19 endpoint heights are also exactly the ties A(x)=B(x). In all other cases B(x)>A(x). For x>=204 the two apices are x−204 and x−74; the eventual gap is 130. Here "eventually" refers only to the finite difference triangle of the attached 39-entry word. A binary row stays binary, and the apex itself is a row, so cooling is equivalent to apex <=1.

For example the synthetic choices x=8,38,68,98 all preserve the original endpoint parity and the moved endpoint residue mod 60 (a half-gap increment of 30 moves a full gap by 60). The apex pairs are (0,12), (0,12), (0,0), (0,24). On this wheel class 68 is the **only** endpoint where both cuts cool. Only x=8 describes the original consecutive-prime pair. Possible primality of an edited endpoint would not by itself make the retained block consecutive.

## Proof and executable certificate

The unchanged core's boundary on either side supplies nonnegative constants c_j. The attached apex is the composition y <- |y−c_j|. Two useful certificates are independent:
1. The inverse image of {0,1} under one fold is obtained by replacing each y by the nonnegative members of {c_j−y,c_j+y}. Reverse the constant list and apply this set rule; it gives the complete cooling set directly, without an arbitrary endpoint ceiling.
2. The sum of the constants is an exact threshold for the affine formula x−sum(c_j), because no pre-fold value can undershoot the next constant for x at least that sum. To verify the ordered comparison and ties it therefore suffices to scan to the larger sum. For nonnegative real x the same inequality holds, as all fold breakpoints are integral and each fold composition is affine between successive integers. The listed cooling intervals and equality intervals also hold over the reals with their usual closed-interval interpretation.

```js
const g=[8,27,3,10,11,18,3,19,5,13,15,5,6,9,13,50,3,7,9,8,3,12,1,9,2,9,10,6,8,10,15,5,22,8,1,11,3,13,9];
const c=g.slice(1), L=[], R=[];
for(let row=c;row.length;row=row.slice(1).map((x,j)=>Math.abs(x-row[j]))){
 L.push(row[0]); R.push(row.at(-1));
}
const F=(H,x)=>H.reduce((y,h)=>Math.abs(y-h),x), sum=H=>H.reduce((a,b)=>a+b,0);
function inv(H){
 let S=new Set([0,1]);
 for(const h of H.slice().reverse()){
  const T=new Set;
  for(const x of S){T.add(h+x);if(h>=x)T.add(h-x)}
  S=T;
 }
 return [...S].sort((a,b)=>a-b);
}
function runs(xs){
 const r=[];
 for(const x of xs){const e=r.at(-1);if(e&&x===e[1]+1)e[1]=x;else r.push([x,x])}
 return JSON.stringify(r);
}
if(sum(L)!==204||sum(R)!==74)throw Error("tail");
const l=inv(L),r=inv(R),ties=[];
for(let x=0;x<=205;x++){const a=F(L,x),b=F(R,x);if(a>b)throw Error(x);if(a===b)ties.push(x)}
if(runs(l)!=="[[0,167],[169,173],[175,193],[195,201],[203,205]]"||
   runs(r)!=="[[53,55],[57,57],[59,69],[71,71],[73,75]]"||runs(r)!==runs(ties))
 throw Error("chambers");
```

## Three archive checks on the interpretation

* [Fixed-path tilings](https://github.com/eliottcassidy2000/math/blob/15a6ad91ccbc8fce29e18794bc7e8598a545d1df/07-reflections/full-vs-fixed-hp-tiling-duality.md) retain the cut. The cold set here is a property of the rooted attachment, not a cyclic multiset statistic.
* [The named-wheel swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md) keeps the cap and both endpoints by moving two interior half-gaps; the only operation here changes one exterior attachment and need not keep the gap cap.
* [The actual neighboring-apex continuation](https://github.com/eliottcassidy2000/math/blob/57b06d0c628ccbf9d96ed12a09e3060855c513a9/research/nemenyi-gilbreath-euler-cut-continuation-and-neighbor-repair.md) can reverse the hot/cold comparison because the core itself changes. The global inequality here is for the single frozen core and does not persist under actual prime appends by this argument. No assertion concerns the prime-2 Gilbreath wall.
