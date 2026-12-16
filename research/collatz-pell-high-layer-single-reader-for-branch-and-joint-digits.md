# One high-layer reader can recover the hidden branch and several live digits

For any finite set of free odd Pell phase primes, put Q equal to their product. Prescribe two compatible low dyadic exponent addresses, one even and one odd, **but do not supply which is realized**. Then arbitrarily many distinct primes, with one finite power at each, individually recover **both the branch and e mod Q** from the unshifted raw seed address. This upgrades the [single-reader known-branch result](https://github.com/eliottcassidy2000/math/blob/92dad2b78b171b6ae84fe1f528a388326f864068/research/collatz-pell-arbitrarily-many-unshifted-injective-prime-power-readers.md) and the [multi-bank branch-and-digit redundancy](https://github.com/eliottcassidy2000/math/blob/6e65d3e99613113bf590a69dee7cd762f26bf770/research/collatz-pell-dyadic-cyclotomic-disjoint-lie-correcting-banks.md). It is a result on a marked two-branch family, not a claim uniform over all unconstrained high dyadic addresses of a rung.

## A bank for a joint target

Let g be a sufficiently large power of two, W=U^g, and N=gQ. Define the integer

    C_g = W^(−φ(Q)/2) Φ_(2Q)(W).

Reciprocity and conjugation show it is an integer. By the unit-circle roots of Φ, its size is at least W^(φ(Q)/2)(1−W^(−1))^φ(Q), hence log C_g > .7 gφ(Q). Every prime in this bank is good once 2g exceeds the norm-one group sizes of the finitely many excluded primes (including prime divisors of Q and denominator primes of the raw label). In detail, Φ_(2Q)(W) divides W^Q+1 and for every odd prime factor the latter forces the order of U to have dyadic part 2g. The prime 2 does not divide the bank: W=1 there and W^Q+1 has the simple factor W+1 modulo 2, distinct from Φ_(2Q) for Q>1. For primes away from 2Q, separability of the cyclotomic factor gives exact order 2Q for W, and therefore 2gQ for U. At the full prime-power factor, U^N=−1. Different layers have disjoint prime supports.

## At most three families of bad centers

Use norm-30 states (6+√6)U^e. Two raw square reads can agree only via common sign or signed conjugation. For a collision that actually changes the target, neither coordinate is zero modulo the observing prime: otherwise the reduced states agree up to common sign, forcing the same digit and parity by exact order. Unit coordinates allow the same four sign/conjugation alternatives at the full prime power. A common sign cannot change the target (its exponent shift is 0 modulo Q and even).

Let the two allowed dyadic phases mod g be a_even and a_odd. Any remaining collision is a signed conjugation whose center b=e+e' modulo N lies in one of the three residue classes

    2a_even,  a_even+a_odd,  2a_odd    (mod g).

That is **at most 3Q centers**, even though neither branch is known. For each prime power that folds, choose one such center. The signed identity implies that K U^b is a scalar modulo that prime power, with K=7+2√6. The [short-relation estimate](https://github.com/eliottcassidy2000/math/blob/9d4b3bbadaa33a00ce603040a0c09335adac056f/research/collatz-pell-common-fold-subexponential-divisor-bound.md) applies to the product of factors sharing b, because U^N=−1. Its log is at most 5√N+3: take n≤ceil(√N) with r≡nb mod N and |r|≤√N, then use the nonzero √6 coefficient of K^n U^r. Thus if every reader folded, log C_g would be at most 3Q(5√(gQ)+3).

For example **g≥1000 Q³/φ(Q)²**, together with the exclusions above, makes the latter strictly less than .7 gφ(Q). This follows by dividing the two positive terms by gφ(Q) and using φ(Q)≤Q. At least one prime-power factor is therefore injective on the joint target across the unknown branch.

## Fault budget

Choose finitely many such layers and fix one compatible dyadic phase per branch at the deepest layer, reducing it for all the others. Both phase choices are public but the realized branch is not. The free Q phase and the compatible earlier marks remain available by CRT on both branches; large representatives stay on the genuine two-square-join family. One reader per layer gives **2t+s+1 distinct unshifted prime-power reports** for t adversarial report replacements and s flagged erasures. This is sharp in this read-count model: with at most 2t+s replies two different targets can follow a common transcript by splitting disagreements between the two lie allowances and erasing up to s others, including with feedback. The bound is about count, not the least possible largest prime or smallest report payload.
