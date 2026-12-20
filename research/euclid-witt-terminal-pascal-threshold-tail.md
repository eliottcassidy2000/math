# The terminal-Pascal threshold is almost always short: two exact tail orders

[Gauss's terminal-Pascal criterion](https://github.com/eliottcassidy2000/math/blob/6f8b285cb0f20e1544c4c71e71d75c418771fae5/research/gauss-witt-two-jet-sharp-separation-borrow-runs.md) says separation J fails to price all two-jet splits by the terminal row precisely when some decrement d≥1 has v_p binom(N,d)>dJ, with N the read count minus two and d≤N. The failure density, over large uniformly sampled read counts, has two explicit leading orders:

    p odd:    p^(−J−1) + p^(−2J−1) + O(p^(−3J)).
    p = 2:    2^(−J−1) + 2^(−2J−2) + O(2^(−3J)).

There is a natural density (not just an asymptotic upper bound). The constants in the errors can be taken absolute over primes p and integers J≥1. For N sampled uniformly in [0,p^L) with L≥2J+2, the same formulas hold with an additional O(p^−L) error.

## Proof

The d=1 obstruction is N positive and divisible by p^(J+1), giving the first term. At d=2 for odd p, v_p binom(N,2)=v_p(N(N−1)); outside the d=1 obstruction it can exceed 2J exactly when N≡1 mod p^(2J+1), excluding 1 itself. At p=2 there is one denominator digit: outside the d=1 event this occurs exactly for N≡1 mod 2^(2J+2), again excluding 1. The second term genuinely has a different binary exponent.

For all d≥3 let h=floor(log_p d). In subtraction of d from N there can be at most h+1 outgoing borrows at digits 0 through h. Above h a borrow cannot restart (all digits of d there are zero); it can only continue through zero digits. Thus more than dJ borrows force all digits h+1 through dJ inclusive of N to be zero. Their cylinder has density p^(−dJ+h)≤d p^(−dJ). For uniform N below p^L this is also an upper bound, since if dJ≥L−1 the required borrow count is impossible. Summing d≥3 bounds the total omitted contribution by O(p^(−3J)).

For a finite set of decrements the obstruction sets are finite unions of congruence cylinders up to finitely many small N: whether there are at least dJ+1 borrows is settled by the first dJ+h+2 digits. To obtain ordinary natural density on arbitrary intervals [0,X), use cylinder counts ≤X p^(−dJ+h)+p^(h+1) (a block of consecutive h+1 residues repeats each period; equivalently there are p^(h+1) allowed residue classes in that cylinder). Only dJ≤floor(log_p X) can contribute. Since p^(h+1)≤p d for fixed p, the sum of these endpoint errors is O_p((log X)^2), which is o(X). The same summable tail bound then justifies the limit after truncating d. The d=1,2 cylinder densities supply the two leading terms.

This is a prevalence law for the sharp threshold in the two-node *supplied-jet* model, not an estimate of which jets are present in the Witt source.
