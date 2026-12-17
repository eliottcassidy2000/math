# The true prime wheel rules out every shortest pinned k-gram alias

The [sharp synthetic width 2k+2](https://github.com/eliottcassidy2000/math/blob/07751e81d5f1768fc900ab22d63df4e72b8d505d/research/gilbreath-directed-k-gram-sharp-synthetic-blind-width.md) has a stronger prime obstruction than the failure of its particular pulse word. **For every k≥2, at width at most 2k+2, no two genuine consecutive-prime half-gap words with the same directed k-gram inventory and first and last k half-gaps can disagree on first failed leading one.** The result already holds under the mod-3 wheel for odd starts above 3. It does not rely on a finite prime sieve. The actual-prime lower bound on blind width is 2k+3.

## The inventories force a binary mirror at the critical width

A k-gram inventory together with the known last k letters determines every directed lag-j pair count for 1≤j<k: project each k-gram to its first and its (j+1)-st letters, then append the pairs whose starts lie beyond the last possible k-gram start. It also determines the single-letter multiset, using the first letter of each gram and the known last k−1 letters.

At width 2k+2, the only hidden positions are k,k+1 (zero-based). The single-letter multiset therefore forces two distinct candidate words to differ by swapping these unequal letters a,b. Both neighboring letters (positions k−1,k+2) must be the same member of {a,b}. Indeed if the outer letters are c,d, the unordered directed edge multisets {ca,ab,bd} and {cb,ba,ad} must match. To contain ab in the second multiset one needs c=a or d=b; to contain ba in the first one needs c=b or d=a. The only joint options are c=d=a and c=d=b.

Now put v=e_a−e_b where e_l is a formal basis vector for the letter l. At lag j≥2, write c,c' for positions k−j,k+1−j and d,d' for positions k+j,k+1+j. Scanning the four changed pairs in the lag inventory gives
```
(e_c−e_c') ⊗ v + v ⊗ (e_d−e_d') = 0.
```
Since v≠0 this forces the first parenthesis to be a scalar multiple λv and the second to be −λv. Inductively the inner flank letters c',d match and belong to {a,b}; hence the outer letters c,d' match and also belong to {a,b}. This induction extends to j=k−1. Thus positions 1,…,k−1 and k+2,…,2k are mirrored, with every letter on those two flanks in {a,b}. For k=2 the adjacent-pair argument is already the whole claim.

## The mod-3 wheel forces the order back

If first-failure depths differ, the two words must start with half-gap 1, then half-gap 2: otherwise both fail already at depth zero or one. Hence a or b equals 2; the first flank and its matching last flank letter are both 2.

Track cumulative half-gap offsets modulo 3, beginning at zero. For real primes above 3 those offsets omit one residue (multiplying by two does not affect whether they fill the wheel). After the first two gaps the set of residues seen is exactly {0,1}, so residue 2 is forbidden. The other letter cannot be 0 mod 3, because then the two marked 2's, with at most zeros and further 2's between, force a visit to residue 2. It cannot be 2 mod 3 for the same reason. Thus the two letter types in the whole interior are 1 and 2 mod 3. To stay inside {0,1}, a nonzero step is uniquely determined by the current residue. At the first swapped position the two tapes have the same current state, so at most one order can be admissible.

The actual prime window starting at 3 fails at depth one because its first two half-gaps are 1,1; it therefore cannot match an end-pinned tape with a different first failure. The initial pair from 2 has half-gap 1/2, not 1, and is outside the odd-start model. For widths ≤2k+1 the pins and single-letter inventory already determine the word, without any wheel argument.

This leaves longer aliases open for k≥3 and does not prove the Gilbreath wall. It shows that the synthetic blind-width sharpness cannot survive the first nontrivial prime wheel by choosing more ingenious interior values.
