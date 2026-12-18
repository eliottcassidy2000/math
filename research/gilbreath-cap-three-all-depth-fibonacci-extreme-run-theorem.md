# Cap-three alternating layers: the Fibonacci quotient holds at every depth

This proves the all-depth extension of [Hadamard's depth-0-to-8 calculation](https://github.com/eliottcassidy2000/math/blob/63e57cce7cfae7ad457b4c7168329305e6b68fa3/research/gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md). The quotient coordinate is the trailing run of outer symbols in the **input row**, not an approximation to the actual arithmetic. Call 0,3 outer and 1,2 inner. Write D for adjacent absolute difference.

## Window lemma

**The apex of a cap-three window is 3 only if the entire window is outer.** Induct on window length. To obtain 3, one of the two parent apices must be 3 and the other 0. Induction makes the entire first parent window outer. The other parent overlaps it in all but one symbol, which lies on the boundary of the other window. Hold the known outer symbols fixed and follow the right or left boundary from that sole unknown digit. At each step the other parent comes entirely from known outer digits and is 0 or 3. The resulting map of the unknown digit is a composition of identities and complements x↦3−x. These maps preserve outer versus inner. Since the other apex is 0, its sole unknown digit is outer too. This proves the claim including the length-one base.

In fact **a window has apex 1 iff it contains an inner digit and its binary Pascal apex is 1**. Absolute difference reduces mod two to XOR, so the actual apex is odd exactly when the binary apex is 1. A window containing an inner digit cannot have apex 3 by the lemma, and a window made entirely of outer digits can only have apex 0 or 3.

## All-depth quotient and exact language

Fix r≥0, start from any cap-three prefix of length r+1, and append symbols while requiring each new length-(r+2) window to have apex 1. The newest digit has coefficient 1 in the binary Pascal apex, so the required parity uniquely determines one outer choice and one inner choice. The inner choice always works. The outer one works iff the preceding r+1 symbols are not all outer.

Thus legal continuations from any prefix are in explicit bijection with binary inner/outer continuations with **no run of r+2 consecutive outer digits**, including any trailing run from the prefix. To reconstruct actual digits, assign the prescribed Pascal parity at each step and then choose the unique digit of the requested type. This is the exact labelled correspondence; there is no additional multiplicity hidden in a quotient class.

The state is the trailing outer-run length 0,…,r+1. An inner symbol resets it to 0, and an outer symbol increments it until r+1. Hadamard's right-edge label is the index of the first inner entry plus one, or zero when there is no inner entry: if a suffix begins with inner and ends in h outer symbols, its apex is inner because the h operations on that boundary are identities or complements against pure-outer sibling cones. Thus the initial h right-edge entries are outer and the next is inner. This identifies the two state labellings.

There is one first return to state 0 of each length 1 through r+2, namely a run of outer digits followed by inner, and no other first return. Consequently the count from **any** prescribed initial multiplicity vector satisfies the (r+2)-step Fibonacci recurrence for all window lengths where the recurrence has the necessary initial counts. Imposing the prime-side left-boundary check through depth r merely selects the starting prefixes: that check is already decided before reading any new symbol. This proves the conjectured quotient and recurrence independently of a finite state enumeration. The distinct run lengths also give distinct right-language classes: a sufficiently long all-outer continuation separates any two different trailing lengths.

No claim is made that the actual prime-gap row reaches an alternating cap-three fold or that this resolves the infinite prime wall. Complementary work on [period-four inputs](https://github.com/eliottcassidy2000/abstract-structures/blob/9b07a3f7e1b71e080e79e61df1352467df3380c3/abstract-concepts/gilbreath-period-four-wall-tribonacci-tetranacci.md) asks for a zero final layer and is a different acceptance condition.

## Short exact replay

```js
function apex(a) {while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
for (let n=1;n<=8;n++) for (let t=0;t<4**n;t++) {
 const a=Array.from({length:n},(_,i)=>t>>>(2*i)&3), x=apex(a);
 const outer=a.every(v=>v===0||v===3);
 if ((x===3&& !outer)||(x===1)!==(!outer && (apex(a.map(v=>v%2))===1))) throw Error(a);
}
```
