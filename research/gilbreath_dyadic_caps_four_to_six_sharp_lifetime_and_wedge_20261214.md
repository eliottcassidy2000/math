# Dyadic caps four through six buy exactly one more row

**Bounded-tape theorem.** For every dyadic period \(P\ge4\) and every cap \(M\in\{4,5,6\}\), the latest first all-zero row on a cyclic nonnegative integer tape is **\(2P-1\)**. The same word \((4,2,1,0,\ldots,0)\) attains the bound for all three caps; its last nonzero row is uniformly 2. Thus the maximum under these caps exceeds the [cap-three lifetime](https://github.com/eliottcassidy2000/math/blob/e1c8ad374a21efdf41c817b45c7050cb27050941/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) by precisely one. Here the cap is an upper bound, not a requirement to contain an entry equal to \(M\). At period two the maximum is two. No bound on an actual prime-gap frontier is assumed.

## Upper bound: check the parity before restarting the clock

Parity evolves by binary adjacent XOR \(\Delta=I+S\). Its \((P-1)\)-st power reads the total parity; its \((P-2)\)-nd power reads the parity sum on the current alternating class. Also \(\Delta^P=0\). We use the [top-color shielding rule](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md): an ancestor interval containing a strict intermediate value cannot produce the cap.

A cap-two cyclic tape always dies by \(P\). If there are no 1s it is already scaled binary. With odd total parity, row \(P-1\) is all ones and the next row is zero. With even total parity and at least one 1, there are at least two 1s, so every interval of length \(P-1\) at row \(P-2\) sees one, and the top color 2 is excluded. Its common parity then makes it constant.

For caps 4, 5 and 6, suppose first that total parity is odd. At row \(P-1\) all values are odd. For cap 5, if there is an intermediate input then all cones exclude 5; otherwise the tape is scaled binary and dies by \(P\). For caps 4 and 6 no shielding is needed on this row. The largest difference between the allowable odd values is at most 4, so row \(P\), divided by two, has cap two. In fact for the desired sharper \(2P-1\), use the row at \(P-1\) itself: it can be written as \(1+2b\) with \(b\) already of cap two. For every positive step \(j\), the row at \(P-1+j\) is twice the \(j\)-th difference row of \(b\). This costs only \(P\) more steps, not \(P+1\).

With even total parity, row \(P-2\) has a common parity. For caps 4 and 5, peel it off and divide by two, giving cap two and a deadline \(2P-2\). For cap 6, the only troublesome value is 6. If at least two top inputs are intermediate, every window of \(P-1\) top cells contains one and 6 is excluded. With no intermediate input the tape is scaled binary. With exactly one intermediate input, even total parity makes that input even, so the **whole original tape** is twice a cap-three tape; it dies by \(2P-2\). Thus even parity never attains \(2P-1\).

## Sharp witness: a three-position charge that walks left

Index top cells by \(0,\ldots,P-1\), with the witness values at \(0,1,2\). For \(0\le t\le P-3\), exactly two cells have height at least two: a 4 at \(-t\) and a 2 at \(1-t\), with positions read modulo \(P\). All other cells are binary, so they are given by their parity, namely the XOR evolution of the singleton at 2.

For \(t\le P-4\), the binary neighbor just left of the 4 is 0: its forward distance to 2 is \(t+3\), outside the dependency interval. The neighbor just right of the 2 is 1: its distance is \(t\), the endpoint coefficient of the XOR stencil. Consequently the two large cells simply walk left together in the next row; the other outputs are binary. At \(t=P-3\), the left neighbor has wrapped to index 2 and is now 1, so row \(P-2\) has a 3 at index 2 and a 2 at index 3 instead. By the even-offset stencil, positions 1 and 0 on row \(P-2\) are respectively 0 and 1. Hence row \(P-1\) is all ones except for a single 3 at index 1. The binary restart is the singleton; its \(P-1\)-st XOR row is all ones, and its \(P\)-th is zero. In the original tape this gives the last row \(2P-2\) all twos.

## Sharp geometric corollary for both interior colors

On the one-sided periodic repetition, mark **all cells of height at least two**, not just the maximal input color. Fix a strict wedge \(x>ct\) and a start \(A>c(2P-2)\). The largest possible leading coefficient of the optimal excess-multiplicity cost through column \(N\) is
\[
\binom{2P-1}{2}\log_{1+1/c}N+O(1)
\]
in the sense that every cap-\(M\) tape of this period has an upper bound of this form and the witness attains it. Indeed no requests are deeper than \(2P-2\). The cover of the complete row of cones of that depth is an upper cover for every tape. For the witness that complete row is present, and each shallower request is contained in the cone at the same left endpoint. The [periodic wedge-cut ledger](https://github.com/eliottcassidy2000/math/blob/c6cdb847c37b454190755d0cc72e413852d486aa/research/gilbreath_periodic_top_band_wedge_logarithmic_exact_cover_20261214.md) applies literally to those maximal intervals. In particular a top-color-only test misses the last and most expensive required band of this witness.

**Archive transfers:** [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps the state that survives the handoff; [the doubling clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) distinguishes address period from lifetime; [the non-overlap palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) prices the actual required cones rather than their color names.

The replay exhausts 467,792 tapes at the stated small caps and periods, and checks the sharp witness through period 512.

```js
console.log((() => {
function step(x){return x.map((u,i)=>Math.abs(u-x[(i+1)%x.length]));}
function lifetime(x){let k=0;while(x.some(Boolean)){x=step(x);k++;}return k;}
let tapes=0;
for(const P of [2,4,8])for(let M=1;M<=(P===8?4:6);M++){
 let best=0;
 for(let k=0;k<(M+1)**P;k++){
  let v=k,x=Array.from({length:P},()=>{const z=v%(M+1);v=Math.floor(v/(M+1));return z;});
  best=Math.max(best,lifetime(x));tapes++;
 }
 const want=P===2?2:M<=2?P:M===3?2*P-2:2*P-1;
 if(best!==want)throw Error([P,M,best,want].join());
}
for(let P=4;P<=512;P*=2){
 const a=Array.from({length:P},(_,i)=>[4,2,1][i]??0);
 if(lifetime(a)!==2*P-1)throw Error("witness");
}
return tapes;
})());
```
