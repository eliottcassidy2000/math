# Gilbreath reset edges: an exact composable worst-height envelope

[The deepest failed suffix test](https://github.com/eliottcassidy2000/math/blob/1f4032dc45604b16fde42ee5b40179866832eef8/research/gilbreath-terminal-reset-exact-deepest-deficit-and-height-three-hole.md) locates the rightmost hole for return to height one. The related [fragmented entrance transfer](https://github.com/eliottcassidy2000/math/blob/c10e8589cb8be655af2cc0679f57be30e3a779ab/research/gilbreath-integer-first-exit-transfer-fragmented-entrances.md) retains individual addresses; these can be fragmented. For the different question of bounding **all** possible terminal heights below a common endpoint cutoff, there is an exact two-number gluing law.

## Sharp envelope and concatenation

Take nonnegative integer drivers \(A=(a_1,\ldots,a_m)\) and let \(F_A(g)\) be the composition of \(g\mapsto|g-a_i|\) in tape order. Put
\[
 S_A=\sum_i a_i,\qquad D_A=\max\bigl(0,\max_i(a_i-\sum_{j>i}a_j)\bigr).
\]
Then \(F_A(g)=g-S_A\) for integers \(g\ge S_A\), while
\[
 \max_{0\le g\le S_A}F_A(g)=D_A.
\]
Indeed for any integer \(B\ge D_A\), reverse induction shows that every input in \([0,B+S_A]\) ends in \([0,B]\): at a given inverse step the remaining acceptance interval is \([0,U]\), and if \(a_i\le U\), its inverse is exactly \([0,U+a_i]\) on the nonnegative integers. Taking \(B=D_A\) gives the upper bound. If \(D_A>0\), choose any maximizing driver \(i\) and take \(g=\sum_{j<i}a_j\). It subtracts to zero just before \(i\), jumps to \(a_i\), and thereafter subtracts the rest without reflection since \(a_i\) exceeds their sum. This realizes \(D_A\) at a named input. The case \(D_A=0\) follows from the upper bound.

The reset envelopes compose by
\[
 (S_A,D_A)\star(S_B,D_B)
   =(S_A+S_B,\ \max(D_B,D_A-S_B)).
\]
This follows directly by splitting the suffix deficits into the two tapes, and proves associativity. The summary retains the exact extremum on the entire low-input interval and the linear high-input tail; it does **not** recover disconnected safe inputs or first-exit addresses. When an entrance is only known to lie in a smaller integer interval, its forward image can instead be propagated exactly as one interval: if it straddles the next driver the lower endpoint becomes zero, and otherwise the lower endpoint is the smaller endpoint distance; the upper endpoint is always the larger endpoint distance. Each fold maps adjacent integers to adjacent integers, so there are no missing outputs in the interval. This is forward range propagation, not taking the hull of a reverse safe set.

For a prime-triangle edge \(c=(p,2a_1,\ldots,2a_m,1)\), appending \(q=p+2g\) leaves final height \(|2F_A(g)-1|\). Over all odd candidates from \(p\) through \(p+2S_A\), the **exact worst** height is \(\max(1,2D_A-1)\). This identifies the necessary distinction between max-height control and first-exit certification. After joining drivers, one can retain the maximizing index by carrying the owner of the larger of the two terms (choose a fixed order in a tie), while the full reverse set still needs its own data.

## A calibration of the induction: one skipped prime already breaks the suffix invariant

[Hardy's ordered-prime barrier](https://github.com/eliottcassidy2000/math/blob/fa1106cea460a838b213f45fb3d0181039fd4038/research/gilbreath-reset-induction-ordered-prime-subsequence-barrier.md) shows that primality alone does not keep the wall. Even the entire *authentic* prefix followed by one non-next prime already breaks the suffix invariant before the actual height changes. The authentic prefix through \(29\) has right edge
\[
(29,6,2,0,0,0,0,0,2,1).
\]
Its old reset ceiling is \(41\). Append \(37\) instead of the next prime \(31\), deliberately skipping \(31\). All inputs are prime and the new wall apex is still \(1\), but the new right edge is
\[
(37,8,2,0,0,0,0,0,0,2,1).
\]
Its first interior driver 8 exceeds the full suffix reserve 6. The updated terminal-defect mark is \(D=2\), and the worst candidate height in the covered lower interval is 3. The maximizing candidate is the repeated endpoint \(37\); it does not prove failure at the next prime \(41\). This isolates the loss of the invariant while respecting the distinction between a certificate being insufficient and the actual apex being wrong.

A small exact replay finds this first such break while taking an authentic prefix and appending any higher prime within its old reset ceiling:
```js
const p=[2,3,5,7,11,13,17,19,23,29,31,37,41,43];
const step=(c,q)=>{const n=[q];for(const v of c)n.push(Math.abs(n.at(-1)-v));return n};
const bad=c=>{let U=1+c.at(-1);for(let j=c.length-2;j>0;j--){if(c[j]>U)return [j,c[j],U];U+=c[j]}return null};
let c=[2], hits=[];
for(let i=1;i<=9;i++){
 c=step(c,p[i]);if(c.at(-1)!==1||bad(c))throw Error("authentic prefix");
 const ceiling=c.reduce((s,x)=>s+x,1);
 for(let j=i+1;j<p.length&&p[j]<=ceiling;j++) {
  const b=step(c,p[j]);if(bad(b))hits.push([p[i],p[j],ceiling,b.at(-1),...bad(b)]);
 }
}
if(String(hits)!=="29,37,41,1,1,8,6")throw Error(hits);
```

Archive transfers: [the first-address sign checksum](https://github.com/eliottcassidy2000/math/blob/5c07c47950e357cd3520da1601f8912dc331d3a4/research/gilbreath-marked-reflection-bit-and-prime-packet-rival.md) preserves a first detection instead of a terminal merge; [the marked Collatz table rail](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) keeps the integer mark when a residue layer folds; [the Mondrian common-forest certificate](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) collapses only the information appropriate for the requested test. Here the authentic next-prime update still needs its own argument; the monoid alone cannot supply it.
