# Every strict sign chamber has admissible gap tapes

The [one-midpoint full-span result](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) is frozen linear transport. Its signs, including any chosen simultaneous invisible edits, admit positive integer gap tapes with a **common prescribed dyadic residue tape**. Both claims are unconditional for admissible offset patterns; occurrence as consecutive prime gaps follows conditionally from Dickson's conjecture, not from the frozen span theorem.

## Unimodular inverse and local admission

Write the absolute-difference rule as (y_{u,i}=|y_{u-1,i}-y_{u-1,i+1}|), and prescribe the strict sign (\epsilon_{u,i}) of the difference independently at every gate. Under the alternating gauge (z_{u,i}=(-1)^i y_{u,i}), the linear rule in this chamber is (z_{u,i}=\epsilon_{u,i}(z_{u-1,i}+z_{u-1,i+1})), exactly the sign convention of the frozen ledger.

Start with apex 1. Given the positive row at depth (u), reconstruct depth (u-1) from right to left via (y_{u-1,i}=y_{u-1,i+1}+\epsilon_{u,i} y_{u,i}). Raise the free right endpoint enough to make the entire row positive. This needs only integer addition and gives the requested strict signs, including at the apex. The signed-difference coordinate change recording the first difference row and the right endpoint has determinant ±1. Iterating gives a unimodular coordinate chart with coordinates the apex and all discarded right endpoints; positivity is a nonempty open cone in that chart.

More generally prescribe residues (b_i\bmod 2^k) for all (P) gaps. For each odd prime (q\le P+1) prescribe any gap residues whose prefix sums, including 0, omit a residue mod (q); taking them all zero suffices. Require the same omitted-class condition at 2 (in particular, all gaps even suffices). Pick one integer vector (b) lifting these prescriptions by CRT. Take (M) to be their common modulus and (v) the positive strict tape constructed above. Then (b+LMv) is in the same sign chamber for every sufficiently large integer (L): each frozen linear form has a strictly positive signed margin at (v), so the scaled term dominates its value at (b). Its offset set is admissible: the small-prime conditions were prescribed, and a prime greater than (P+1) cannot be covered by (P+1) offsets.

Thus every strict sign pattern occurs in every locally admissible prescribed residue class of this kind. The statement concerns separate tapes in separate chambers, not the same tape executing several sign choices.

## Two width-eight checks

These two positive gap tapes are congruent coordinatewise mod 8, with residue 2 at index 1 and 0 elsewhere, and all gaps are divisible by 3, 5 and 7.

| negative gates (depth, zero-based index) | gaps | apex |
|---|---|---:|
| (4,0) | 123480, 70562, 35280, 16800, 7560, 3360, 1680, 840 | 842 |
| (4,0), (3,1) | 78120, 55442, 35280, 16800, 7560, 3360, 1680, 840 | 850 |

Replay by adjacent absolute differences gives these exact signs and heights. The apex residues mod 16 are 10 versus 2. For even gaps, a divided-mod-eight coefficient mask is read one digit higher on the unhalved tape. Here the edited four-source mask picks up the one marked half-gap parity.

## Conditional insertion as consecutive primes

Let (0=h_0<h_1<\cdots<h_P) be one of the admissible offset sets. For each hole (t) in the interval choose a separate prime (q_t>h_P). By CRT choose (A\equiv-t\pmod {q_t}) simultaneously, with (Q=\prod_t q_t). In the progression (Qn+A), each hole is composite for all sufficiently large (n). At primes dividing (Q), each endpoint form (Qn+A+h_i) is nonzero modulo that prime, because its matching hole is distinct and has distance less than (q_t). At any prime not dividing (Q), admissibility of the original offsets is unchanged by the affine reparametrization. [Dickson's linear prime-tuples conjecture](https://oeis.org/w/images/2/22/A_new_extension_of_Dirichlet%27s_theorem_on_prime_numbers.pdf) would therefore make all endpoint forms prime infinitely often. The prescribed block would then consist of consecutive primes.

This identifies a limitation of local congruence filters for interior sign restrictions, not a sign construction in the array anchored at the prime 2, and not a proof of Gilbreath. The distinction matches the atlas's [joint vs separate CRT lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md): here the real cone and finite residue charts do glue, whereas prime realization remains a separate step.
