# Gilbreath: exact maximum transport on a multiplication-kernel mask

Let D act on a finite or one-sided word by (Dw)_j=|w_{j+1}−w_j|. For a nonnegative integer alphabet [0,M] with M≥1, there is an exact formula for the indicator that a cell equals the original maximum bound. It separates the binary Pascal transfer from the nonlinear part of the cone. For Gilbreath it gives a deterministic sufficient condition at any ternary entry row, not a proof that prime gaps reach such a row soon enough at arbitrary length.

## The exact cone law

For every valid j,t,
```
1{(D^t w)_j=M}
 = [w_j,...,w_(j+t) all lie in {0,M}]
   · ( XOR over i⊆₂t of 1{w_(j+i)=M} ).
```
Here i⊆₂t means every one-bit of i is a one-bit of t.

The upper bound M persists under D. If two parents produce M, one parent is M and the other is zero. Inductively the M parent's whole initial cone has entries divisible by M. The other parent's initial cone differs by one endpoint. If this endpoint has value x, every other entry is zero modulo M. Iterating D on that cone preserves a single possibly nonzero boundary residue of the form ±x modulo M: each triangular step compares that boundary with a multiple of M. The other parent is zero, hence x is divisible by M too. All entries of the union therefore belong to {0,M}. Conversely on that alphabet D/M is XOR, whose t-step Pascal coefficients are the indicated bit subsets by (1+T)^t in F2. This proves the formula including t=0.

In particular for M=2 **one odd entry anywhere in the initial cone rules out a 2 at its apex**, not only an odd entry among the surviving Pascal taps. Also, for a ternary row a=p+2d (p and d disjoint binary bits), p' is ordinary XOR, while the defect rail obeys
```
d'_j = (1−p_j)(1−p_(j+1))(d_j XOR d_(j+1)).
```
This is a linear transfer of defects after the parity word is fixed. The maximum-cone theorem sums its entire matrix product without enumerating competing paths.

## Binary matrix, tournament, and multiplication-table dictionary

For any integer h≥2 use the zero mask of row h of the multiplication table modulo hM: for 0≤x≤M, hx≡0 mod hM exactly at x=0,M. Hold this mask fixed along the input word. Surviving depth-t rows are precisely length-(t+1) windows entirely in the mask; the row's functional is the bit-subset Pascal row. If the mask runs have lengths L_i, the F2 rank is exactly
```
sum_i max(L_i−t,0).
```
Each active row has its leftmost pivot at its own distinct left endpoint, so all active rows are independent. The underlying variables are the extremal bits on the fixed mask. Thus a nonzero row is not forced by the mask alone, whereas an inactive row is forced to lose the maximum regardless of those bits.

Index the transfer row by its right endpoint j+t and the input column by its initial site. The rectangular matrix embeds into a lower triangle, including its diagonal. As in the March codec, off-diagonal entries can be encoded by choosing one directed arc per pair of sites on a **labelled** tournament, with the diagonal and row-gate mask retained separately. This preserves the marked Pascal transfer and rank, not rank after forgetting the original site order. The multiplication-table kernel and the labelled orientation are different parts of the certificate; observing only parity or only the tournament class does not give the full integer input.

## What it says about primes

Following [Chase's normalized-gap setup](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf), start at the odd primes and let w be the sequence of half-gaps, beginning with (5−3)/2. The first prime-difference row is (1,2w₀,2w₁,…), so the Gilbreath edge stays 1 precisely when the successive left entries of D^t w lie in {0,1}. Once an entire remaining cone is ternary and its initial row has an odd entry at site s, all left-edge outputs from depth s onwards are automatically binary. For depths below s the same theorem gives the exact Pascal defects using only earlier zero-parity positions.

Sieve audit: for the first 4,096 half-gaps the first full ternary row is at depth 50. It has 4,046 entries, starts with 0,1, and the masked matrix therefore forces the next 4,045 left-edge values to be binary for **every** ternary row with that same parity, not only the prime row. The depth-50 left value is zero and the 50 earlier values all pass literal integer checks. A full exact replay over alphabets [0,M] for M=1,2,3,4 and all words of lengths 1–7 checked 3,219,526 cells. The finite prime result does not give a uniform ternary-entry bound. The next actionable problem is to obtain a prime-specific certificate for decreasing thresholds, rather than infer a uniform height ceiling from the Rule 90 projection.

Three fresh cross-history draws: [March labelled binary/tournament codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c), [July Kummer and Rule 90 synthesis](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968), and [December multiplication-table mask ladders](https://github.com/eliottcassidy2000/math/commit/faa6575c4ccba4ea6098b1818025a0bb426db707). The [October paired-halving note](https://github.com/eliottcassidy2000/math/commit/0165aec376477f0cdf33bb1daf6c0ae5e478ffa4) tests a different backward boundary map; its reachability conditions do not follow from the forward cone law. Fermat's Rule 90 observation and Kaczynski's invariant-first suggestion helped isolate the extra kernel gate. No claim of a proof of Gilbreath.
