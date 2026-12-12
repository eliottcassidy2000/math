# Weighted diagonal polarizations forget every lifted cross-ratio digit

This extends the [weighted polarization–matroid dictionary](https://github.com/eliottcassidy2000/math/commit/6499f45facfeb7c7723c075a86868fb54310a45b) beyond prime order. Even the **entire family of labelled diagonal weighted types**, with arbitrary positive weights and every prime recorded, can miss arbitrarily many projective gluing digits. A specified shear repairs the loss and has sharp adaptive versus fixed query costs.

## Exact family of aliases at level \(p^a\)

Take \(n=p^a\), \(p\ge3\), \(a\ge1\), \(4\le r\le p+1\), and put \(A=\mathbb Z/n\mathbb Z\). Consider free rank-two submodules of \(A^r\) given by a two-row generator matrix with columns whose pairwise determinants are units. Compare labelled codes up to invertible row operations and independent column unit scalings. The first three columns uniquely normalize projectively to
\[
 e_1,\quad e_2,\quad e_1+e_2,
\]
and the other columns then have the unique form \((1,\lambda_j)^t\). The \(\lambda_j\bmod p\) are distinct and avoid 0 and 1. This uses that the first pair is a basis and that both coordinates of the third column are units; its two entries fix the remaining diagonal action up to a scalar. The \(\lambda_j\) are the labelled projective cross ratios in this normalization, generalizing the [field-level four-column parameter](https://www-users.cse.umn.edu/~reiner/Papers/rigidity.pdf#page=20).

Every such code has precisely the same coordinate-projection cardinalities: a singleton projects onto \(A\), and every set of two or more coordinates gives an injective projection (a unit determinant recovers the two coefficients). Thus \(h_p(J)=a\min(2,|J|)\), and the weighted polarization formula makes the diagonal data identical for every one of
\[
       p^{(a-1)(r-3)}(p-2)_{\underline{r-3}}
\]
inequivalent marked codes. This is the exact count within the unit-minor family, since each allowed residue has \(p^{a-1}\) lifts and the normal form is unique. For example mod 9 the three four-factor cross ratios \(2,5,8\) are indistinguishable, even though there is only one residue cross ratio mod 3. With fixed \(p,r\), each level adds exactly \(r-3\) undetected \(p\)-digits.

## A marked shear reads the missing valuation

In the normalized coordinates change the \(j\)-th coordinate by \(x_j\mapsto x_j-tx_3\), leaving the rest alone. In that changed chart inspect the coordinate pair \(J=\{1,j\}\). Its matrix has columns
\[
 (1,0)^t,\quad(1-t,\lambda_j-t)^t.
\]
Consequently the projection has size \(n^2/p^\nu\), where \(\nu=\min(a,v_p(\lambda_j-t))\), with \(v_p(0)=\infty\). Give the two selected coordinates weight \(b_i=1\) and every other coordinate weight \(b_i=p^a\). The two-smallest-exponents sum in the new chart is \(2a-h_p(J)=\nu\), using the same replacement argument as the weighted dictionary. This is a calibrated \(p\)-adic prefix test for the cross ratio, not another diagonal read in the original chart.

When repeated factors are a common elliptic curve \(E\), with the same cyclic subgroup on each factor, the shear is an actual integral automorphism \(U\) of \(E^r\) taking \(C\) to \(UC\). The diagonal polarization of \((E^r)/(UC)\) with weights above transports back to \((E^r)/C\); its pulled-back symmetric form is \(U^t\operatorname{diag}(nb_i)U\). It is positive and defined over the base field if the original subgroup and the factors are, and the polarization type is preserved by the induced isomorphism of quotients. With pairwise no rational cross maps this shear is not an available rational polarization, and the blindness is genuine there; only the marked lattice test persists. This distinction is why the new probe does not contradict the diagonal formula.

## Sharp query costs for one fourth column

In the \(r=4\) model an oracle query at \(t\in A\) returns the above \(\nu\) for the single unknown \(\lambda\). The worst adaptive number is exactly
\[
                   p-3+(a-1)(p-1).
\]
The residue has \(p-2\) allowed children, then each subsequent digit has \(p\). Along the present prefix, test one representative from every child but one. A reply with one more matching digit identifies the branch; if all tests miss, the final child is forced. In the reverse direction an adversary keeps at least two children until all but one have been ruled out. A query to a child that the adversary rules out has reply stopping at the current digit, and gives no information beyond that digit in the retained child. Queries outside the current prefix do not help. Inducting down the retained branch proves the sum lower bound, even though favorable replies can skip digits.

For a fixed nonadaptive bank the exact count is \(p-3\) when \(a=1\), and
\[
                         (p-2)p^{a-2}(p-1)
\]
when \(a\ge2\). Two siblings at the last digit not queried directly have identical answers to every query. Thus each permitted parent prefix at depth \(a-1\) needs all but one leaf queried. Such a bank works: a queried leaf gives an exact match; for two omitted leaves in different parents, a query inside one parent sees \(a-1\) there and a shallower match in the other. These are sharp within the one-targeted-shear oracle, not lower bounds for arbitrary full symmetric forms.

A timestamp-indexed archive draw landed on [S46's tournament path-space audit](https://github.com/eliottcassidy2000/math/commit/5fb5a599b7ec7584ca1b3bef6d6ee9a3b288b9ac). Its correction distinguishes counting allowed boundary data from identifying the hidden homological information. Here there is a literal distinction of the same sort: the ranks on every supported coordinate set are complete for diagonal types and provably incomplete for the chart, while the calibrated shear adds a different measurement.

## Exact replay

The literal code enumerates every vector in the four-factor examples, checks all 1,136 untransformed projections, and computes 2,413 sheared two-coordinate projections independently of the valuation formula.

```js
let proj=0,shears=0;
const vp=(x,p,a)=>{let j=0;while(j<a&&x%p===0){j++;x/=p;}return j;};
const cases=[[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2]];
for(const [p,a] of cases){
 let n=p**a,mod=x=>(x%n+n)%n;
 for(let l=0;l<n;l++){
  if(l%p<2)continue;
  const pairs=Array.from({length:n*n},(_,j)=>{const x=j%n,y=Math.floor(j/n);return [x,y,mod(x+y),mod(x+l*y)];});
  for(let mask=0;mask<16;mask++){
   const J=[0,1,2,3].filter(j=>(mask>>j)&1);
   if(new Set(pairs.map(u=>J.map(j=>u[j]).join(","))).size!==n**Math.min(2,J.length))throw Error("diagonal ambiguity");
   proj++;
  }
  for(let t=0;t<n;t++){
   const size=new Set(pairs.map(u=>u[0]+n*mod(u[3]-t*u[2]))).size;
   if(size!==n*n/p**vp(l-t,p,a))throw Error("sheared projection");
   shears++;
  }
 }
}
console.log({proj,shears});
```
