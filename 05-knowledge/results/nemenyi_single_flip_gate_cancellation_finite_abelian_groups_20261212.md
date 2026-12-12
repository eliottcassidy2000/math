# Every finite abelian group occurs as a cancellation law for tournament gluing

The [arbitrary-dilation construction](https://github.com/eliottcassidy2000/math/commit/60d0c4e80b5e72afb4a79e9d53d2088bb353997b) gives one hole of each prescribed order. Inspired by the [mixed-plane cancellation graph](https://github.com/eliottcassidy2000/math/commit/ef268a6fc4cc0e2fd9c9f16a3c692ebb184834fc), we now classify **all** rationally fillable signed-lattice demands on those fixed supports, even allowing unequal vertex margins on each cycle. The result is additive: any finite abelian group can be realized, and a collection of holes cancels exactly when its group labels sum to zero.

## One block: all supported margins

Use the two single-coordinate-flip gates of the earlier construction. The first gate is a star, so its leaf demands force its color totals. In the second gate, a \(q\)-block has \(n=q+1\) induced even cycles, in separate even-tag layers. Cycle \(i\) omits color pair \((a_i,b_i)\). The matched \(a\) edges include two copies of every remaining \(a_j\), and the other matching does the same for \(b_j\).

Fix nonnegative integer endpoint margins, zero outside the indicated supports, for which a nonnegative rational filling exists. On cycle \(i\) there is an integer reference edge solution, possibly signed. To obtain one, set one distinguished \(a\)-edge to zero and solve uniquely around the cycle. Consistency of the final equation follows from equality of the sums of the even and odd vertex margins, which follows from rational feasibility. All other solutions differ by \(+z_i\) on one matching and \(-z_i\) on the other. Nonnegativity gives a closed interval with **integer** endpoints for \(z_i\). This reference choice is linear in the margins.

Let \(\delta_{a_j}\) and \(\delta_{b_j}\) be the star's color totals minus the reference color totals. Rational feasibility gives \(\delta_{b_j}=-\delta_{a_j}\), because the two matchings trade these two totals oppositely. Full signed-lattice membership is **equivalent** to all \(\delta_{a_j}\) being even. For necessity, any edge toggling coordinate \(j\) contributes 1 mod 2 to the sum of the two endpoint bits in that coordinate, while the other colors contribute 0. Thus parity of each color total is fixed by the endpoint margins, even for signed tables. For sufficiency, use alternating signed squares in the whole cube to transport \(2\) units from each \(b_j\) to \(a_j\), or vice versa, while changing no vertex margin. Once the color totals agree, use signed integer transportation within each color to obtain a signed lift.

In this even sector put \(u_j=\delta_{a_j}/2\). The unique forced parameters are
\[
\sum_{i\ne j}z_i=u_j,
\qquad z_i=\frac{\sum_j u_j}{q}-u_i.
\]
Rational feasibility already places these parameters in their allowed intervals. They are all integers exactly when
\[
\rho=\sum_j u_j\pmod q
\]
vanishes. If they are integers, nonnegative integer transportation within colors completes the filling. Changing the integer reference adds a vector in \((J-I)\mathbb Z^n\) to the half-difference up to sign, and hence does not change this residue. The minimal dilation of a supported demand is exactly the additive order of its residue.

## Combine blocks, then combine reports

For \(G=\bigoplus_{\nu}\mathbb Z/q_\nu\), put the blocks in disjoint active color sets. Give every cycle across all blocks a distinct even tag of one common length. The first gate is a **single** star at zero with one leaf for every active color. The second gate has no edge between layers, since their tags differ in at least two coordinates. This prevents unintended couplings, even after reports are added. The only color totals used in the nonnegative calculation belong to their own blocks.

The signed-lattice rationally feasible demands on this support are closed under componentwise addition. The reference construction is linear, so their residues form an additive map to \(G\). It is onto: in a block choose all cycle vertex margins equal to 1 and put \(u_j=r\) for every \(j\), for \(0\le r<q_\nu\). These demands have \(z_i=r/q_\nu\) and residue \(r\), independently in every block. Its kernel is precisely the integrally fillable demands.

Consequently all cancellation laws of finite abelian groups occur in these marked tournament gates. The maximum length of a minimal cancelling list of holes is the [Davenport constant](https://imsc.uni-graz.at/geroldinger/46-zero-sum-problems-and-coverings.pdf) of \(G\), the maximal length of a zero-sum sequence with no nonempty proper zero-sum subsequence. In a cyclic \(q\)-block that length is \(q\), by the partial-sum argument and \(q\) copies of residue 1. Noncyclic cancellation is different: in \((\mathbb Z/2)^2\), the three distinct nonzero residues fill together and no proper nonempty sublist fills, although each individual hole has exact dilation 2.

## An exact count on a fixed slice

If the even and odd vertex margins on cycle \(i\) are all the same integer \(h_i\ge0\), take the reference all-\(b\) solution. Then the interval is \(0\le z_i\le h_i\). With the \(h_i\) fixed, the number of different admissible star margin vectors is
\[
\prod_i(h_i+1)+(q-1)\prod_i h_i.
\]
The first term counts integer fillings. Each nonzero residue contributes exactly \(\prod_i h_i\) holes: the parameters all have fractional part \(r/q\), with \(h_i\) choices independently on cycle \(i\). The invertible real map \(J-I\) ensures distinct choices correspond to distinct margins.

The result concerns the explicit growing-order, marked single-flip supports. It does not assert this additive classification for the fixed generic mixed-plane model or for arbitrary tournament-gluing supports.

## Small exact replay

```js
const vector=(bounds,visit)=>{
 const v=[];
 function f(i){if(i===bounds.length){visit(v.slice());return;}
  for(let x=0;x<=bounds[i];x++){v[i]=x;f(i+1);}
 }
 f(0);
};
const sum=x=>x.reduce((s,a)=>s+a,0), prod=x=>x.reduce((s,a)=>s*a,1);
const check=b=>{if(!b)throw Error("certificate mismatch");};
function replay(q,h) {
 const n=q+1;
 const targetBounds=h.map(x=>sum(h)-x);
 const grades=Array(q).fill(0), goods=new Map();
 vector(h,z=>{goods.set(z.map(x=>sum(z)-x).join(),z);});
 vector(targetBounds,v=>{
  const s=sum(v), num=v.map(x=>s-q*x);
  if(num.some((x,i)=>x<0||x>q*h[i]))return;
  const r=s%q;
  grades[r]++;
  check((r===0)===goods.has(v.join()));
 });
 check(grades[0]===prod(h.map(x=>x+1)));
 check(grades.slice(1).every(x=>x===prod(h)));
}
for(let q=2;q<=6;q++){
 replay(q,Array(q+1).fill(1));
 replay(q,Array.from({length:q+1},(_,i)=>i%2?2:1));
 replay(q,Array.from({length:q+1},(_,i)=>i%2?1:0));
}
function zero(v){return v.every(x=>x%2===0);}
const V=[[1,0],[0,1],[1,1]];
for(let m=1;m<8;m++){
 const w=V.filter((_,i)=>m&(1<<i));
 check(zero([sum(w.map(x=>x[0])),sum(w.map(x=>x[1]))])===(m===7));
}
console.log("slice counts and non-cyclic three-report cancellation passed");
```
