# Thirty-nine offsets, four Rule 90 readings and one extra bit

**FINITE-EXACT, with a universal local consequence for consecutive primes.**
Take 39 primes larger than 37 spanning at most 182. Their diameter is exactly 182, they are consecutive, and their 38 half-gaps $g$ have the following properties under $Dg_i=|g_{i+1}-g_i|$.

* Every full cut $D^d g$ through $d=35$ has gcd one. Thus a strip in $\{0,h\}$ with $h>1$ cannot contain the cut, even if no actual $h$ is required.
* Every cut from $d=16$ onward is binary. Five bits determine the **entire normalized input**. Four are ordinary entries of $D^{20}g$ and the fifth is one XOR of second bits of the input.
* Among any 12 consecutive candidate starting ranks, at most two can begin such blocks. If there are two in ten ranks, their ranks differ by two.

These are implications. [Big O Speedrun on prime gaps](https://bigospeedrun.com/other/prime-gaps) motivated testing the parameters 39 and 182. A translate with **two** primes among 39 offsets would give no such 39-prime block. We use no prime-tuple existence or complexity claim from that site. The local result gives a certificate for a dense window when present. Its sparseness limits its use for [growing-depth cuts](GILBREATH-ARITHMETIC-TURNS.md).

## Exhaustion on missing residues

Subtract the first offset and halve. For every odd prime $p\le37$ the set $B\subseteq[0,91]$ of integers must miss a residue modulo $p$ since $2$ is invertible and no listed prime is divisible by $p$. Zero is compulsory. Larger primes impose no admissibility condition on 39 or 40 offsets. The prime 2 is handled by doubling.

Start with all 92 sites. If all classes of a tested prime are occupied, every admissible subset containing zero must avoid one of the nonzero classes. Branch on which to delete. Merge identical allowed sets, discard sets too small, and when all tests pass output every subset of the required size containing zero. This gives every model of the projected constraints. Equivalently, introduce a Boolean variable for each site and one missing-class flag per nonzero residue per prime. A selected flag forbids each of its sites by a binary clause. Require at least one flag per prime and exactly the target number of sites. Count **site projections** since multiple flags may encode the same set. This is the shared-constraint idea behind the [3-SAT prompt](https://bigospeedrun.com/3sat) in a small instance where residue masks already do the elimination.

| Size | Distinct domains visited above cutoff, inclusive | Sets | Reflection pairs |
|---:|---:|---:|---:|
|39|410|26|13|
|40|158|0|0|

All 26 contain 91. An intervening prime would give an admissible 40-set. For overlaps at distance $s$ in prime rank compare the last $39-s$ offsets of one pattern, translated back to zero, with the first $39-s$ of the other. For $1\le s\le9$ only $s=2$ occurs. Its eight directed edges have disjoint source and target sets. Three starts in 12 ranks would therefore have two successive spacings of two, impossible. These are necessary overlap tests, with no assertion that the pairs occur in the primes.

## What an optimal five-bit code remembers

For every one of the 26 admissible sets, take successive differences of its half-offsets. The first all-binary row and first row of gcd different from one have distributions

| First binary depth | 4 | 7 | 9 | 14 | 16 |
|---|---:|---:|---:|---:|---:|
| Patterns |12|2|8|2|2|

| First nonprimitive depth |36|37|None through 37|
|---|---:|---:|---:|
| Patterns |4|4|18|

Index from zero. As $20=16+4$, the four requested entries are
$$
 (D^{20}g)_j=\bigoplus_{u\in\{0,4,16,20\}}(g_{j+u}\bmod 2),
 \qquad j=4,6,9,10.
$$
This is Pascal parity, equivalently Rule 90 on a tilted lattice, with binary values guaranteed by the table. Append
$$
 \bigoplus_{j\in\{1,3,31,35,37\}}(\lfloor g_j/2\rfloor\bmod2).
$$
All 26 words give distinct codes. Four bits could distinguish at most 16. Optimality here concerns the **admissible family**, independent of how many are ever realized.

Even all Rule 90 readings together give only 22 classes. The four doubletons differ by replacing $(3,4,3)$ by $(7,2,1)$ at position 33 or 35, or by reflecting these moves. Each replacement preserves total length and individual parities. The integer rows differ through depth eight, then coincide at nine. Thus all later readings, even with full integer heights, lose the distinction. This is an explicit boundary on solving the inverse problem from switches far below the top. For one example the two words have maximum 4 and 7 on their last three sites, yet their parity evolutions agree from the outset.

**Reproduction.** Run `python3 gilbreath_39_182.py` here. The [standalone checker](gilbreath_39_182.py) uses only integer operations. The depth bounds are sharp inside this family. The variable-size question is how long a primitive cut can be certified from the missing-residue masks alone as diameter grows. The [wheel counterexamples](GILBREATH-HOT-TURNS.md) caution against extrapolating from one small diameter.
