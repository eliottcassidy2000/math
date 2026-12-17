# Only the top signed stencil is needed for the sharp dyadic return

The [signed difference flag](https://github.com/eliottcassidy2000/math/blob/4e1631ee93db43a6933187ce260e7e03477da32a/research/heraclitus_gilbreath_signed_difference_flag_sharp_period.md) gives a small general-depth clock when every layer's signs repeat. For modulus 2^k, we can drop the layer marks entirely and obtain the exact universal clock from the **top signed stencil** and output residue alone. This is distinct from assuming the [carry-corrected row](https://github.com/eliottcassidy2000/math/blob/c57f4a1d6f19404efdb45d8792e425618859a7e1/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) repeats: the aggregate carry may change.

Fix a depth d≥1. At each output i, resolve the absolute comparisons using their actual signs, so the depth-d value is y_i=sum_(j=0)^d c_(i,j)x_(i+j) for the input half-gaps x. The top stencil is the ordered coefficient vector c_(i,*). Its first and last entries are ±1, by the unique extreme paths. Modulo two its entries are binom(d,j), because folds become XOR. Suppose the *pair* (top stencil, output) repeats with phase P modulo 2^k on the observed output stretch. Write P=q u with q odd and u a power of two, and let V be the least power of two at least d+u. Then the input residues have period dividing
```
q V 2^(k−1)
```
where both indices lie in the supporting input block.

## Companion proof

The unit rightmost coefficient makes each observed top equation an affine step on the d consecutive input residues. Periodically extend the **equations**, not the absolute-difference triangle: the recurrence has a unique forward continuation for each initial seed and matches the actual observed inputs through the last available window. Its affine step matrices are periodic with P. Modulo two, every seed solves the fixed equation (1+S)^d x=y, where y has period dividing P. Therefore each seed is fixed after qV steps: the polynomial (1+S)^d(1+S^P) divides 1+S^(qV). Since qV is a multiple of P and every seed returns, the affine return at qV is the identity modulo two. This is an identity of the augmented (d+1)×(d+1) matrices, witnessed by the zero state and each basis state. Repeated squaring gains one digit per step. Thus all seeds return by qV·2^(k−1) modulo 2^k, with the correct phase, so the whole continued residue tape repeats and the finite conclusion follows.

Sharpness as a universal residue model already holds with the constant ordinary signed-difference stencil, by the [exact shift-order calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/30c5c06b3b557ad09af7aa8d4c80df962f3ef418/concepts/guarded-computation/gilbreath-carry-corrected-exact-prime-power-shift-order.md). Moreover any finite example from that linear model can be realized by nonnegative integer absolute differences: choose integer lifts, then add a sufficiently large multiple of 2^k binom(i+d,d). Every forward difference through depth d becomes positive on the finite tape, and its residues are unchanged. This realization need not stay within a fixed alphabet or be a prime tape.

## The weaker mark really occurs on consecutive primes

Starting at 1793237, the next ten primes are 1793251,1793263,1793303,1793321,1793329,1793357,1793359,1793369,1793383,1793387. Their half-gaps are (7,6,20,9,4,14,1,5,7,2). In the seven depth-three windows, the stencil/output pairs mod 4 begin
```
(3,1,1,3):2   (1,1,1,1):3   (1,3,1,3):1   (3,3,1,1):2
```
and then the first three repeat. However the first-layer signs in windows 0 and 4 are respectively (−,+,−) and (+,−,+), so the phase-four layered mark fails. The tape was verified by Eratosthenes sieve through 2,000,000. This witnesses the distinction between markings, not an actual full period of length 16. The universal return was independently checked on 2,376 initial states for depths 1–9, phases 1–11 and precisions mod 2 through mod 16, allowing arbitrary lifted interior coefficients congruent to Pascal and verifying each calculated return.

When a periodic band bit together with the residue uniquely identifies every gap, take the least common multiple of the band period and this return. The prime boundaries then give the existing logarithmic primorial cap. For a hot two-band row, the band period is a power of two at most V, so no extra inflation is needed. Nothing here forces the top stencil and row residue to repeat in ordinary prime sequences.
