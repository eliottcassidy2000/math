# Prescribed Collatz words and terminal residues at exact tournament order

**Proved using the mixed-modulus compiler.** Fix any nonempty shortcut Collatz prefix \(v\) whose first step is odd. Let the desired *terminal* data be an arbitrary dyadic residue modulo \(2^b\), a unit modulo \(3^r\) (\(r\ge1\)), and an arbitrary residue modulo \(m\) with \((m,6)=1\). There is a suffix of length at most \(\lfloor(13(r-1)+81)/6\rfloor+2\) such that, at every sufficiently large prescribed order, a literal strong tournament's Hamilton count really follows \(v\) then that suffix and reaches all the terminal residues. Write \(H\) for the combined word length and \(a=H+b\). The order threshold is
\[
                 N\ \ge\ C\bigl((a+1)^2+(a+1)\log(2m)\bigr).
\]
At each such order the construction supplies distinct actual terminal integers in the prescribed class, exponentially many for fixed data. Neither the itinerary nor its starting integer is a formal assignment on the residue graph. This is not a claim that every positive integer can be the target, or that a specified starting count has that itinerary.

## 1. Use exactly \(r\) new odd steps to erase the ternary start

The [ternary lookahead controller](collatz_ternary_lookahead_potential_20261210.md) constructs a suffix \(w\) having exactly \(r\) odd steps: strip \(r-1\) digits, then take one odd step and at most one even step for the last digit. Its affine output modulo \(3^r\) is the prescribed unit for **every** input residue. Thus prepending the fixed word \(v\) does not change that ternary terminal data. If there is no preassigned prefix, use \(w\) itself.

For \(vw\), write the affine map as \(F(x)=(3^s x+c)/2^H\), with \(s\) its total odd count. Successively reading the parities selects a single valid start cylinder \(x\equiv x_0\bmod2^H\); its base residue \(x_0\) is odd by the first step. On that cylinder
\[
                       F(x_0+2^H t)=F(x_0)+3^s t .
\]
Inverting the odd slope modulo \(2^b\) selects one start residue modulo \(2^{H+b}\). Independently, the start modulo \(m\) must be \(3^{-s}(2^H y_m-c)\) for the chosen odd-part target \(y_m\). No raw \(3^r\)-constraint at all is paid for by the starting count. In contrast, if a word has at least one odd step, its output cannot be a multiple of 3: after the last odd step it is a unit and subsequent divisions by 2 preserve that. The unit requirement is exact, not a shortcoming of the compiler.

## 2. Lift the complete start prescription at the exact physical order

Apply [fixed-inventory mixed-order compilation](chan_pak_mixed_exact_order_twisted_inventory_20261210.md) to the one start residue at \(2^a\) and the one at \(m\). The starting count is odd, its parity word is actually valid, and affine substitution proves the terminal assertions. Taking the smallest furnished order gives starting and terminal counts of size at most
\[
                        \exp\!\bigl(O(a^2+(a+1)\log(2m))\bigr),
\]
since every literal suffix update has logarithmic growth bounded by a constant times its vertex cost and the output affine multiplier is at most exponential in \(H\) on positive integers. This is a quasi-polynomial height bound in the corresponding finite modulus, in contrast with the [fixed ordinary S225 graft-depth construction](chan_pak_collatz_ternary_erasure_clocks_20261210.md), where a progressing depth can be exponential in the number of digits.

The same proof can use the injective packing variant of the exact-order compiler. Distinct starting counts give distinct outputs because the same affine map has positive slope, so its fixed-inventory lower bound on the number of different heights in a class transfers **without pigeonholing terminal words or changing the order**. For fixed finite data it is exponential in \(N\). This is a statement about an arithmetic progression of outputs sampled through strong graphs, not an interval of elementary Collatz values.
