# A single shifted parity row gives a permanent penultimate-payment bound

Use the [anchored reverse-Lucas proof](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure), [the integer terminal-collar lemma and asymptotic penultimate bound](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath-odd-failure-penultimate-payment.md), and the [actual 26-bit prime-shift witness](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md). The two-unit anchored case was already excluded; the new conclusion concerns **every odd first failure**, even with arbitrarily many units of loss.

**Theorem.** If the normalized consecutive-prime wall first fails at an odd height h≥3, then on every larger-parent route its entry into the terminal height h+1 must occur **after row 67,108,864**. When it exists, this entry is its penultimate positive payment. This uniform effective delay does not say the entry can never occur or rule out even first failures.

## The two words

Let b be the binary top half-gap tape, D=1+shift over F₂, and d the candidate first-failure depth. Let s be the last prior depth with wall value 1, and u the first row of the final h+1 plateau of the ancestry before the last positive payment. The terminal strip in row s reads (1,…,1,h+1), and the entire support at row u of the rightmost h+1 is divisible by h+1. Since h+1 is even, its binary descendant at any row P with u≤P≤s consists of s−P+1 newest zeros.

More generally, if an anchored binary row D^P b contains both consecutive words **11** and **101**, wholly among indices 0,…,B, then an odd first failure at d≥P+B+1 must have u>P:
- If P>s, the terminal strip propagates to a single rightmost 1 in row P mod 2 (we use that h is odd and P≤d). This contradicts even the word 11 alone.
- If u≤P≤s, reverse row P across the marked terminal: call the bits r_j on 0≤j≤d−P. They begin with s−P+1 zeros. After s−P differences the reversed row is (0,1,…,1). With m=s−P, finite series inversion gives R(z)=z^(m+1)/(1+z)^(m+1), through degree d−P. Thus r_0=0 and r_j=[m is a submask of j−1] for j≥1. If m is odd then its ones are isolated, so no 11. If m is even, the bits on upper arguments 2l and 2l+1 agree, so no 101. Our words are palindromic and lie strictly before the terminal index in forward indexing, hence strictly at positive reversed indices. Both options contradict an actual read.

The same argument at any binary row q with these two words gives a cheap alternative to a longer witness, and does not require q to be a power of two. At a dyadic P its physical read is just b_i XOR b_(i+P).

## Effective cutoff without a source bound

At P=2^26, the pinned segmented-prime replay gives 11 at index 3 and 101 at index 10 of D^P b, so B=12. For d≥P+13 the theorem follows directly. For smaller d use [Odlyzko's published verification](https://doi.org/10.1090/S0025-5718-1993-1192979-9) of the ordinary prime-2 wall through primes below 10^13. The segmented witness itself reaches prime 1,339,484,623, which already suffices for this depth cutoff. Normalization is compatible: the raw even gap row starts with 1 followed by twice the odd-prime half-gap tape; as long as the ordinary wall stays 1, its next value is |1−2h| at a normalized wall height h, so its 1 forces h∈{0,1}. This uses no bound on the size or factors of the source height. It complements the asymptotic u>d^(1−ε) theorem, whose onset is not effective.

The proof deliberately keeps the terminal index marked. Reading a cyclic word instead would admit a spurious word straddling the exceptional j=0 and would invalidate the submask argument. At an even first failure h+1 is odd, so divisibility of the support does not force a zero binary collar; this proof does not transfer.
