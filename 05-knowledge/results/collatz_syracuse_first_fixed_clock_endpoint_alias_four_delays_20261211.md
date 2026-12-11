# The first fixed-clock Syracuse endpoint aliases require four extra delays

**PROVED.** Condition the \(k\)-step geometric Syracuse law on total exponent \(k+d\), and read the endpoint modulo \(3^k\). For \(d\le3\), distinct exponent words have distinct endpoints. For \(d=4\) and \(k\ge3\), there are exactly \(k-2\) collision classes, each of size two. Thus allowing clustered extra delays has a sharp first effect, in contrast to the [binary-delay isometry](collatz_syracuse_fixed_clock_mixing_and_binary_delay_isometry_20261211.md), which remains injective for every count of binary extra delays.

List the positions of individual extra delays in sorted order, with multiplicity, using coordinates \(0,\ldots,k-1\); denote them \(e_1\le\cdots\le e_d\). The colliding pairs at \(d=4\) are precisely
\[
 (e,e,k-2,k-2)
 \quad\longleftrightarrow\quad
 (e+1,k-2,k-2,k-1),
 \qquad 0\le e\le k-3 .
\]
When \(e=k-3\), the right-hand side has three extras at \(k-2\). For \(d=2\), the full conditioned law has exact squared primitive \(L^2\) norm
\[
 \frac1{\binom{k+1}{2}}-\frac{k-1}{\binom{k+1}{2}^2}.
\]
This is a residue-distribution claim, not an inverse-orbit termination claim.

## A radix rewrite

Write \(X=3/2\). Summation by parts in the Syracuse offset gives
\[
 Y_k+1\equiv \sum_{j=1}^d 2^{-j}X^{e_j}\pmod{3^k}.
\]
Indeed if \(D_i\) is cumulative extra delay through the \(i\)-th step, the unreduced expression for \(Y_k\) is \(\frac12\sum_{i=1}^k X^{i-1}2^{-D_i}\). Use \(X-1=1/2\); the boundary term \(X^k2^{-D_k}\) vanishes modulo \(3^k\), and the successive drops \(2^{-D_{i-1}}-2^{-D_i}\) split into individual powers \(2^{-j}\). The identity \(3X^j=2X^{j+1}\) gives the only carry needed below.

In a putative collision cancel any common initial delay positions and scale by a power of 2, leaving \(r\le d\) terms on each side. If the earliest remaining position is \(e\) and occurs on only one side, its multiplicity \(h\) there must be even: its coefficient \(1-2^{-h}\) is nonzero modulo 3 for odd \(h\). Necessarily \(e\le k-2\) since the other side begins later. All leading coefficient tests below are modulo 3 after removing the power of \(X\).

## Through three delays

For two terms, the multiple-position word \((h,h)\) contributes \(\frac12 X^{h+1}\). The separate-word value for \(e<f\) is \(\frac12 X^e+\frac14 X^f\). A cross-type match requires \(e=h+1\), and the leftover \(\frac14 X^f\) is nonzero. Two separate-position words have different residues by the binary-delay argument. Two multiple-position words have distinct leading valuations \(h+1\), with only \(h=k-1\) vanishing. One term is immediate.

For \(r=3\), the first side must have two copies of \(e\) and one later \(j\), with value \(\frac12 X^{e+1}+\frac18 X^j\). If \(j=e+1\) its leading coefficient is \(5/8\equiv1\), but on the other side the residue at that position is either 0 or 2. Otherwise the other side needs one or three copies at \(e+1\). Three copies leave \( \frac14 X^{e+2}\) after subtracting \(\frac12 X^{e+1}\); it cannot equal \(\frac18 X^j\) by leading valuation and coefficient. One copy reduces, after scaling by 8, to comparing \(X^j\) with \(2X^u+X^v\), \(e+1<u\le v\). That expression has leading coefficient 2, also after rewriting it as \(2X^{u+1}\) if \(u=v\). In the latter case it could vanish modulo \(3^k\), but \(X^j\) never does. Hence there are no three-term collisions.

## Exactly four delays

A common initial delay would leave only three terms, so none can occur in a collision. Four copies at the earlier position would give \((5/8)X^{e+1}\) with leading coefficient 1, impossible against the other side's residue 0 or 2 there. Hence the first side has \(e,e,j,l\) with \(e<j\le l\). Its value is \(\frac12 X^{e+1}+\frac18 X^j+\frac1{16}X^l\). If just one of \(j,l\) is \(e+1\), the leading coefficient is again 1 and impossible. In the remaining cases the other side has one or three copies of \(e+1\).

* **Both \(j,l=e+1\).** If the other side has one copy there, cancel the common value \(\frac12X^{e+1}\) and multiply by 16. It would require \(2X^{e+2}=4X^u+2X^v+X^w\), with \(e+1<u\le v\le w\). At \(e+2\) the possible right coefficients are \(0,4,6,7\), none 2 modulo 3. If \(e+2=k\) the other three positions cannot exist. If the other side instead has three copies of \(e+1\) and one \(w>e+1\), the difference multiplied by 16 is \(2X^{e+2}+X^w\). To cancel its leading term one needs \(w=e+2\), then its valuation is \(e+3\). This gives exactly \(e=k-3\).
* **Both \(j,l>e+1\).** Cancel \(\frac12X^{e+1}\) and multiply by 16. The first side is \(2X^j+X^l\), rewritten as \(2X^{j+1}\) if \(j=l\). If the other side has one copy of \(e+1\), it is \(4X^u+2X^v+X^w\) with all three positions later. A single or triple minimum on that side gives leading residue 1, impossible. A double minimum gives \(4X^{u+1}+X^w\); the only leading residue 2 occurs at \(w=u+1\), yielding \(5X^{u+1}\). If \(j<l\), matching the leading valuation leaves a difference \(3X^j-X^l=2X^{j+1}-X^l\), still nonzero. Thus \(j=l=u\), and the difference becomes \(3X^{u+1}\), whose valuation is at least \(k\) exactly at \(u=k-2\) since \(w=u+1\le k-1\). If the other side has three copies of \(e+1\), its residual is \(4X^{e+2}+X^w\), now with \(w\ge e+2\). It has the required leading residue only at \(w=e+2\); the same comparison would require \(j=l=e+1\), contrary to the case assumption.

These comparisons also cover trailing vanishing: the only expression on the left of the last bullet that can itself vanish has \(j=l=k-1\), and none of the listed right-hand residuals vanishes (a doubled minimum has an available strictly later third position and hence valuation at most \(k-1\)). The paired witnesses are distinct classes, because their original sum in the radix rewrite has leading valuation \(e+1\), different for each \(e\).

## The exact two-delay energy

Primitive additive averaging contributes 1 for a zero difference, \(-1/2\) for valuation \(k-1\), and zero otherwise. At \(d=2\) the endpoints are injective. Among unordered distinct pairs, the two multiple-position words at \(k-2,k-1\) give one valuation-\(k-1\) pair. The mixed-type comparisons give \(k-2\) such pairs: \(e=h+1\), \(f=k-1\), and \(1\le e\le k-2\). No pair of separate-position words contributes at that valuation. Thus the \(k-1\) close pairs give the displayed correction to inverse support size (for \(k=1\) the formula is trivial).

## Replay

Node: all 6,182 words for orders 2–12 and extra totals 0–4, including the exact count of two-delay primitive near-collisions.

```js
function pc(x,p){let v=0;while(x&&x%p===0){x/=p;v++;}return v}
let levels=0, words=0;
for(let k=2;k<=12;k++){
 const q=3**k,h=(q+1)/2;
 for(let d=0;d<=4;d++){
  const groups=new Map();let tot=0;
  function run(i,left,p,u,v){
   if(i===k){if(left)return;tot++;if(!groups.has(u))groups.set(u,[]);groups.get(u).push(v);return;}
   for(let x=0;x<=left;x++){
    let a=p;for(let z=0;z<=x;z++)a=a*h%q;
    run(i+1,left-x,a,(u+3**i*a)%q,[...v,x]);
   }
  }
  run(0,d,1,0,[]);
  if(tot-groups.size!==(d===4?Math.max(k-2,0):0))throw Error([k,d]);
  if(d===4&&[...groups.values()].some(g=>g.length>2))throw Error("three");
  if(d===2){
   const A=[...groups.keys()];let R=0;for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(pc(Math.abs(A[i]-A[j]),3)===k-1)R++;
   if(R!==k-1)throw Error("energy");
  }
  words+=tot;levels++;
 }
}
console.log({levels,words});
```
