# The cap-two strip transfers only phase-matched excess to the left wall

The [one-contact reduction](https://github.com/eliottcassidy2000/abstract-structures/commit/f5b547c5fe1a61323286fe13db18766ddf70164b) allows a height-two cell in column 1 if it arrives on the safe left parity. The [zero-toll Young region](https://github.com/eliottcassidy2000/math/commit/69cdaba1b3d0a97e863d8165d7a8bd90cffd25d7) says that all paths to a fixed even source are free if one is free. Combine these into an exact arbitrary-width map. It needs a strip capped at two only, not a binary wall or a bound on all orange cells in a wedge.

Write X_i(t+1)=|X_i(t)−X_(i+1)(t)| for the actual even-prime-gap half-array. Fix a column r>=1 and a start time t0, and suppose columns 0,...,r are capped at two for t>=t0. Let p_i(t)=X_i(t) mod 2, and let Z_i(t) be the height-two indicator. Let L(s) be the length of the initial all-even run in the actual full row at time s, namely the first column with p_i(s)=1 (infinity if none). This color is entirely Pascal-linear on the top half-gaps.

For any t>t0 the exact formula for the left height-two indicator consists of:
1. A possible initial term: if t−t0<L(t0), XOR the Z_j(t0) for 0<=j<r such that binom(t−t0,j) is odd.
2. For each boundary contact Z_r(s)=1 with t0<=s<=t−r, XOR one contribution exactly when
```
        r <= k=t−s < L(s)
        and binom(k−1,r−1) is odd.
```
If a displayed test fails the contact contributes zero. These contributions must be added by XOR, not by maximum or ordinary integer addition.

## Proof: count only free first-hit routes

For any parents in {0,1,2}, a child has height two iff both parents are even and exactly one has height two. The marker equation is therefore
```
Z_i(t+1)=(1+p_i(t))(1+p_(i+1)(t)) (Z_i(t)+Z_(i+1)(t))
```
over F2. Expand it along backward paths, stopping on the initial interior or at the first visit to the prescribed column r. A path with a nonzero gate at every step has even child, chosen parent, and sibling throughout.

For a path from an apex to a prescribed source in an earlier row, having zero gates nowhere (all steps permitted) and an even source is equivalent to the whole apex interval in that earlier row being even. Indeed, reverse along that path: the chosen source has even parity, and at each enlargement the sibling parity contains the newly exposed endpoint with coefficient one in its Pascal XOR, so the new endpoint must also be even. The converse is immediate from the linear propagation of parity. The same argument applies to routes confined to the strip: this is a statement about the underlying actual parity triangle, even if the full earlier interval extends past r and has values above two there. No use is made of heights there, only parities. For first hit at r and age k, the final move must be right, so there are binom(k−1,r−1) paths, all free or all blocked by the just-proved color test at row s. For an initial source j<r there are binom(t−t0,j) paths, and they never hit r. This proves the formula.

## What actually suffices for a base-case proof

If r is dyadic, the first-hit binomial is odd iff k is a positive multiple of r. Each height-two contact then sends one finite arithmetic progression of marked times,
```
      s+r, s+2r, ..., strictly before s+L(s).
```
It is therefore an interval on a single phase of the time clock. Its two endpoint toggles determine it, and different contacts may cancel. A sufficient but not necessary arithmetic target is L(s)<=r whenever Z_r(s)=1. It requires neither a binary right wall nor the orange-free outer wedge. The exact target permits surviving progressions provided the marked XOR vanishes at the left wall. One must also account for the initial term and check the genuinely finite earlier depths.

In fact it is enough first to prove that some fixed column r is eventually capped at two. The unconditional [nonperiodic Pascal parity on each fixed prime column](https://github.com/eliottcassidy2000/math/commit/4405e388f228938b04bca7a6baa590ab06d9fe9b) supplies infinitely many ones. Once a right-hand driver is capped at two, its left neighbor, while above two, loses at least one at each such one and never increases. Thus it eventually enters the same cap and stays there; induct left to obtain the strip. A finite initial marker can no longer survive once t−t0>=L(t0), and every L(s) is finite: otherwise a fixed finite forward difference of the prime mod-four color tape would be eventually zero, forcing that tape eventually periodic, contrary to the two-color string property. In the actual array p_i(s) is the (s+1)-st forward difference of that color. At dyadic s+1=P, the initial-even test is just equality c_i=c_(i+P) over the required initial block, with no comparison signs. This identifies a combination of one-column height control and marked prime-residue agreement that would establish base Gilbreath, without first proving physical tiling, a width-sized cold corridor, or even a binary boundary column. Neither the eventual height cap nor the needed contact/cancellation property is proved here.

## Finite replay

```js
let checks=0,R=19;
function rand(n){R=(Math.imul(R,1664525)+1013904223)>>>0;return (R>>>10)%n;}
const luc=(a,b)=>a>=b&&b>=0&&(a&b)===b;
for(let z=0;z<100;z++){
 const X=[Array.from({length:43},()=>rand(3))];
 for(let t=1;t<=20;t++){const x=X.at(-1);X.push(x.slice(1).map((u,i)=>Math.abs(u-x[i])));}
 const L=X.map(x=>{const j=x.findIndex(y=>y&1);return j<0?x.length:j;});
 for(let t0=0;t0<4;t0++)for(let r=1;r<=8;r++)for(let t=t0+1;t<=19;t++){
  const h=t-t0;let q=0;
  if(h<L[t0])for(let j=0;j<r&&j<=h;j++)if(luc(h,j))q^=+(X[t0][j]===2);
  for(let s=t0;s<=t-r;s++){const k=t-s;if(k<L[s]&&luc(k-1,r-1))q^=+(X[s][r]===2);}
  if(q!==+(X[t][0]===2))throw Error("cap-two transfer");
  checks++;
 }
}
if(checks!==56000)throw Error("replay count");
```
