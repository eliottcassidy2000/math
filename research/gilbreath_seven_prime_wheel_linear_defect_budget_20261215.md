# Six wheel factors survive a defect budget growing linearly with tent width

The [one-defect result](https://github.com/eliottcassidy2000/math/commit/7ad5fd0dbbc31c1ddabdf3ed46ee48e240c69) and the [two/three-defect exception table](https://github.com/eliottcassidy2000/math/blob/70ce89fad8e18c40d6166b59df8b6059536b826c/research/gilbreath_seven_prime_wheel_two_and_three_defect_thresholds.md) test entire tents with finitely many missed labels. The following bound uses **disjoint bad-label windows inside the ramps**, giving a new statement when the allowed misses grow with the width.

Consider a sharp tent at positive parameter q and scale s coprime to 15. Suppose all but K of its physical labels are primes larger than 29. If
```text
K < 4 floor(q/10005) + 2 [q mod 10005 >= 350],
```
then **at least six of 7,11,13,17,19,23,29 divide s**. This holds for all integer q, not only prime widths. The displayed common bound is not promised sharp. For example at q=100000 it still forces six factors with 37 missed labels, hence s>=7,436,429. A sharper pair-specific graph is also available below.

## A bare rising block, with no starting or terminal tie

For each pair (a,b) of the seven primes, put P=15ab. If neither divides s, normalize the labels and half-gaps by s mod P. At an interior ramp time h, let v_h be the current normalized half-gap and t_h the label after it. A signed size-h move changes the half-gap by ±h and adds twice its new value to the label. Start at time 0 with **arbitrary** height and any unit label, without checking two initial repeated gaps. The recurrence in the replay counts zero-defect paths from this larger frontier. Its least extinction length L is as follows in pair order:
```text
[[7,11,37],[7,13,37],[7,17,37],[7,19,37],[7,23,37],[7,29,37],[11,13,82],[11,17,86],[11,19,97],[11,23,97],[11,29,97],[13,17,90],[13,19,127],[13,23,144],[13,29,144],[17,19,184],[17,23,178],[17,29,202],[19,23,232],[19,29,288],[23,29,349]]
```
For wheels containing 7 one may instead use the shorter period P=105 and L=37 by discarding the other extra wheel. For all pairs P>=2L+3.

## One obstruction repeats twice per wheel period on each ramp

Early in a complete period, moves jP+1,...,jP+L reproduce the bare block. Their labels t_(jP),...,t_(jP+L) cannot all be units.

Late in a period, moves jP+P−L,...,jP+P−1 have the same allowed magnitudes as L,...,1 read backwards, because signs may be reversed modulo P. If a segment with these reversed steps is traversed backwards and its labels negated, it again obeys the original recurrence. There is one endpoint offset to retain: reversing a state (v_h,t_h) changes its label to 2v_h−t_h=−t_(h−1), because the reverse state reads the label on the other side of the same gap. Thus the window from t_(jP+P−L−2) to t_(jP+P−1), which contains all the labels of the reversed read, must contain a nonunit. The early and late windows are disjoint by P>=2L+3, and complete periods do not share windows.

For a width-q tent, use each ramp from its exterior endpoint up to time q−1, reading the right ramp backwards with negation. These two truncated scans are disjoint in physical labels: if the original positions start at 0, after the first two repeated gaps the left scan has label index 2+h, and the right scan has label index 2q+1−h. At h=q−1 they stop on opposite sides of the central gap. Thus q usable positions per ramp give the forced number of distinct bad labels
```text
B(P,L;q) = 4 floor(q/P) + 2 [q mod P >= L+1].
```
A remainder may supply the early window; we have not charged a possibly available partial late window. On unit scale at P each such nonunit is among the K exceptions, since an actual prime larger than 29 is a unit. Make (a,b) an obstruction edge whenever K<B(P,L;q): at least one of its vertices divides s. The resulting graph supplies the usual vertex-cover bound (including the shorter 105 period where applicable).

Finally P<=10005 and L<=349 on all 21 wheels. If floor(q/P) exceeds floor(q/10005), its complete periods already win against the common bound; if they are equal, the remainder at P is at least the remainder at 10005. Therefore K below the displayed common bound keeps every edge of K_7, proving the six-factor claim. This argument counts actual physical exceptions without combining separate sign words on different wheels. It does not establish any prime occurrence.

## Exact bare-frontier replay

```js
function bare(ps,cap){
 const P=ps.reduce((a,b)=>a*b,1),N=BigInt(P),one=1n,mask=(one<<N)-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));
 const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
 let A=Array(P).fill(U),G=Array(P).fill(0n);
 for(let q=1;q<=cap;q++){
  let alive=false,h=q%P;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   const z=A[a]|A[b],w=(((z<<sh[v])|(z>>rest[v]))&mask)&U;
   G[v]=w;if(w)alive=true;
  }
  if(!alive)return q;[A,G]=[G,A];
 }
 return null;
}
const checks=[[7,11,37],[7,13,37],[7,17,37],[7,19,37],[7,23,37],[7,29,37],[11,13,82],[11,17,86],[11,19,97],[11,23,97],[11,29,97],[13,17,90],[13,19,127],[13,23,144],[13,29,144],[17,19,184],[17,23,178],[17,29,202],[19,23,232],[19,29,288],[23,29,349]];
for(const [a,b,L] of checks)if(bare([3,5,a,b],L)!==L || 15*a*b < 2*L+3)
 throw Error("wheel "+[a,b,L]);
if(bare([3,5,7],37)!==37)throw Error("105 core");
```
