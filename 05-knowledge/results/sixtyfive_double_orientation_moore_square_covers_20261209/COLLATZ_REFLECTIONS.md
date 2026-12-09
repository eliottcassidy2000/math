# The two 49-reflections are minimal positive Collatz programs

The [shared square-sum chart](SQUARE_SUM_FOLDS.md) uses \(R(x)=-x\), \(S(x)=11-x\bmod49\). There is a literal realization of both as finite shortcut Collatz packets, applied to inputs carrying their required parity address. This is not an assertion that an integer can choose a packet without satisfying its guards.

## 1. The programs and the shortest possible length

Use 0 for \(x/2\) and 1 for \((3x+1)/2\), writing bits in execution order. The table is exact over the integers before reducing:
\[
\begin{array}{c|c|c|c|c}
\text{target mark}&\text{word}&T^9(x)&x\bmod512&\text{least positive landing}\\\hline
R&000010011&(27x+784)/512 &464 &26\\
S&000001011&(27x+928)/512 &288 &17
\end{array}
\]
Since \(512\equiv22,\ 27\equiv-22\bmod49\), the linear part is −1 on the quotient. The offsets give 0 and 11 respectively: \(784\equiv0\), \(928\equiv 11\cdot512\bmod49\). The two cylinder representatives were checked by literally applying each bit; all lifts add 512 to the input and 27 to its output.

Both nine-step words are shortest. Modulo 49 the powers of 3 have order 42; \(2=3^{26}\), \(-1=3^{21}\). A length k word with o odd inputs has multiplier \(-1\) only if \(o\equiv21+26k\bmod42\). At \(k=1,\ldots,8\) the required least residues are \(5,31,15,41,25,9,35,19\), all larger than k. At k=9 the required o is 3. Thus both reflections occupy exactly the same minimum scale, with a literal ternary numerator \(3^3\) and denominator \(2^9\).

## 2. One finite depth can reproduce every turn, but not lift a periodic positive loop

Every finite sequence of R and S programs can be applied to arbitrarily large positive integers in any prescribed residue mod 49. Concatenate the two words; the ordinary parity-address bijection gives a single class mod \(2^{9h}\) for h programs. Specify the starting quotient address with CRT. The same integer realizes both readouts at every intermediate stage, not one independently chosen integer per stage.

On each positive cylinder the integer decreases across the block; the maximum output/input ratio is \(17/288\), since the positive additive term makes the ratio greatest at the least positive representative (and \(26/464<17/288\)). Consequently h programs force the starting integer to be at least \((288/17)^h\). An infinite reflected itinerary can specify a 2-adic address, but not a single positive integer following this contracting script forever. In particular the quotient rotation \(SR:x\mapsto x+11\) has order 49, while each finite positive realization of its entire return word ends at a much smaller number in the **same** residue class, never at the same number. This is a mathematically exact warning against treating projected recurrence as integer recurrence.

## 3. Inject the old 65→49 step without freezing the next address

The actual shortcut itinerary \(65\to98\to49\) has two bits 10. The whole ray
\[
 65+196j\ \longmapsto\ 49+147j,\qquad j\ge0,
\]
uses that same itinerary and enters quotient address 0. Because 147 is odd, the landing can also be placed in the required dyadic cylinder of **any prescribed finite sequence** of the reflected programs. Choose j in the resulting residue class, and then large enough for all positive readings. The literal seed 65 is not claimed to take whichever program is requested. The coupled result is instead an infinite bank of its arithmetic lifts, with the common square-sum chart inherited and only the unobserved dyadic phase adjusted.

This is the distinction needed for continued Collatz proof attempts and for the tournament analogy: a two-direction reader and absolute descent are simultaneously preserved on each chosen finite witness, but an arbitrary seed has only its one true parity history. On the Chan–Pak side, [the earlier 65 tournament pair](../65_odd_sockets_moore_doubling_20261130/README.md) makes the same warning concrete: 65 is realizable and its true odd Collatz trajectory reaches the forbidden total 7. Realizability is not a spectrum closure under that rule.
