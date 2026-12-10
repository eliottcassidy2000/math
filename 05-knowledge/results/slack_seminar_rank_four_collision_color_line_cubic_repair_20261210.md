# One line and one rainbow repair the whole four-color deletion collision

The [42-site pair](slack_seminar_rank_four_all_unmarked_deletion_decks_collision_20261210.md) and its [four-weight generalization](slack_seminar_rank_four_flag_collision_four_color_rigidity_20261210.md) agree on all unbranched histories. Euler's threshold test gives a grouped second-moment repair across the genuine four-weight region. A simpler probe below uses exactly one first-mark ledger and one second-mark ledger. Its difference is **\(24h^3\)** with \(h=c/8\), independent of the other three weights and their order.

Let \(a,b,c,d\) denote the four weight colors as in the four-color note (respectively \(18,22,24,26\) at length 42), all numerically distinct. Ignore the zero word in ledger notation.

* Keep only first sites whose shortening has color ledger \(a^2 b^2 c\,d^2\).
* For each such first site, let \(s\) count *individual* allowable second sites whose subsequent shortening has exactly one word of each of \(a,b,d\), and none of \(c\). Keep the counts grouped by first site.

Then the two distributions of \(s\), including multiplicities of first sites, are
\[
 A:\quad 8h\ (h\text{ times}),\quad 2h\ (2h\text{ times});
 \qquad
 B:\quad 4h\ (3h\text{ times}).
\]
Consequently both sums equal \(12h^2\), while the unnormalized second moments are \(72h^3\) and \(48h^3\). Equivalently, conditioned on this ledger, the normalized variance of the number of continuations divided by \(h\) is \(8\) versus \(0\). Every valid distinct-site code in the family has \(c>0\), so this one conditional statistic always separates.

## Proof and geometric repair

The three color-\(c\) directions \(\{1,2,3\}\) are the nonzero vectors of a projective line in the word-parameter space. A column label \(x\) leaves exactly one color-\(c\) direction in its perpendicular exactly when \(x\) is not perpendicular to the whole line. Among those labels, computing the four color totals under \(x\cdot v=0\) gives it precisely at labels \(x=6,9,15\), in both charts. These labels themselves form a projective line in the column space. Their Walsh multiplicity is \(c/8=h\) at each label. Thus the first-ledger condition selects an observable three-way group, without supplying geometric labels to the statistic.

The first-mark condition can in fact be reduced to *no parity loss in any color*. In [Shannon's additive read](slack_seminar_one_mark_parity_span_exact_reconstruction_20261210.md), the class XORs here are \((15,6,0,9)\) in A and \((15,9,0,6)\) in B. Their common span \(W=\{0,6,9,15\}\) is self-perpendicular: \(6\) and \(9\) have even weight and disjoint supports. The loss-parity vector at \(x\) pairs \(x\) against the class XORs. Hence it vanishes exactly on \(W^\perp=W\), recovering exactly the same three root labels without their full first-mark ledgers. In label space the first-mark parity read is the quotient by \(W\); the one conditional variance probes precisely its zero fiber.

For \(x\) of this group, take the partner set by testing the nonzero \(v\) satisfying \(v\cdot x=v\cdot y=0\). The partner labels are:
 
| First label | Chart A | Chart B |
|---|---|---|
| 6 | \(1,3,5,7,9,11,13,15\) | \(3,5,9,15\) |
| 9 | \(6,15\) | \(6,7,14,15\) |
| 15 | \(6,9\) | \(2,6,9,13\) |

No row includes its first label. For these six partner sets \(Y\), the sums
\[
 S_j=\sum_{y\in Y}\sum_{v:\,\mathrm{color}(v)=j}(-1)^{y\cdot v}
\]
are \((0,0,-|Y|,0)\) in color order \(a,b,c,d\). The inverse Walsh formula \(m_y=-\sum_v w_v(-1)^{y\cdot v}/8\) therefore gives \(\sum_{y\in Y}m_y=|Y|h\), proving the claim.

The common three-point core contains all its pairwise connections in both charts. The difference is in allocation of the six outside label connections: they concentrate at one root in A and split two per root in B. This gives a concrete \(3+1\) decomposition: the three roots and the exterior, with an exact variance measuring how they are joined. The flat pair count sees the same external weighted budget even after the first ledger is specified. Keeping just the row grouping, not extra deletion depth or all semantic data, makes the distinction.

### Replay

```js
const C=[
 [[5,11,14,15],[6,7,10,13],[1,2,3],[4,8,9,12]],
 [[5,11,14,15],[7,9,10,13],[1,2,3],[4,6,8,12]]];
const P=Array.from({length:15},(_,i)=>i+1);
const p=x=>(x^(x>>1)^(x>>2)^(x>>3))&1;
const L=(c,...xs)=>c.map(V=>V.filter(v=>xs.every(x=>!p(v&x))).length).join('');
const S=(c,Y)=>c.map(V=>Y.reduce((t,y)=>t+
  V.reduce((u,v)=>u+(-1)**p(v&y),0),0));
for(const [g,c] of C.entries()){
 const X=P.filter(x=>L(c,x)==='2212');
 if(X.join()!=='6,9,15')throw Error('first ledger');
 const sizes=X.map(x=>{
  if(S(c,[x]).join()!=='0,0,-1,0')throw Error('first weight');
  const Y=P.filter(y=>L(c,x,y)==='1101');
  if(Y.includes(x)||S(c,Y).join()!==[0,0,-Y.length,0].join())throw Error('partner');
  return Y.length;
 });
 if(sizes.join()!==['8,2,2','4,4,4'][g])throw Error('wrong degree list');
}
```
