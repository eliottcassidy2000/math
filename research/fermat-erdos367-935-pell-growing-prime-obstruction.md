# An unconditional growing-prime cutoff on the Pell branch of Erdős 367/935

The linked [Foundation-0 study](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/README.md) derives upper bounds from ABC. The formal [#935 statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) also distinguishes the conditional upper and unconditional Pell lower branches. This note does not validate the upstream ABC proof; it gives an ABC-free restriction on where the Pell lower branch could ever produce a fixed extra power of n.

## The prime-growth theorem

Let alpha=3+sqrt(8), x_j+y_j sqrt(8)=alpha^j, N_j=8y_j²=x_j²-1. Fix any finite set of integral offsets C contained in {2,3,...}. For Y>=2, let R(Y,j) be the complete Y-smooth part of product_{c in C}(N_j+c), counting all valuations, not just repeated primes. Then

    log R(Y,j) <<_C Y³ log(2j).

Consequently if Y=o((j/log(2j))^(1/3)), the contribution of all primes <=Y beyond the two known powerful entries is N_j^{o(1)}. Equivalently for any eta>0, the primes <=(log N_j)^(1/3-eta) cannot produce a fixed exponent gain above N_j². If restricted to primes split in all the fields below, replace Y³ by Y².

Proof. Set W=alpha^(2j). Then 4(N_j+c)=W+W^(-1)+4c-2, hence

    4W(N_j+c)=(W-beta_c)(W-beta_c^(-1)),
    beta_c=1-2c+2 sqrt(c(c-1)).

Both alpha and beta_c are algebraic integer units, beta_c and its inverse negative in the real embedding, so no factor on the right vanishes. The field K_c=Q(sqrt(2),sqrt(c(c-1))) is biquadratic or quadratic of degree at most 4. Its Galois group has exponent two, so every residue degree f_P is at most two; its ramification degree is at most four.

Use [Yu's p-adic logarithmic-form estimate](https://www.degruyterbrill.com/document/doi/10.1515/FORUM.2007.009/html), specifically the bound in terms of p^f/(f log p)^2, the product of modified heights max(h(gamma),log p), and log B (see [explicit corollary](https://portal.mardi4nfdi.de/wiki/Item%3AQ4260440)). For two fixed nonzero algebraic units the two modified heights are O_C(log p) and cancel this denominator. The exponent bound B is max(3,2j), so ord_P(W beta_c^{±1}-1) <<_C p^f log(2j) uniformly in the rational prime p. This is applicable to nonzero differences, whether the units are multiplicatively dependent or not; the dependent case also follows from lifting powers of a unit. Dividing by ramification index to normalize v_p and using the factorization gives v_p(N_j+c) <<_C p² log(2j). The denominator 4 at p=2 can only reduce this valuation. For split primes f=1 the bound is O_C(p log j). Summation via Chebyshev, sum_{p<=Y}p² log p << Y³ and sum p log p << Y², proves the stated estimates. Since log N_j=2j log alpha+O(1), the cutoff follows.

For a block of fixed length, primes in its first two entries and another entry must divide a fixed offset difference. Thus the difference between the powerful part of the product and N_j(N_j+1) times the extra factors is bounded by the full extra product; the small-prime budget above remains an upper bound on any extra powerful contribution. This does not bound the powerful part from primes exceeding Y or prove the conjecture for starts off the Pell branch.

## A special-offset exact factorization (square-sum connection)

When c=x_s²=N_s+1 for fixed s>=1, the same formula splits over the original Pell field:

    N_j+x_s²=x_(j+s) x_(j-s)    (j>s),

by the identity cosh(a+b) cosh(a-b)=cosh² a+cosh² b-1. For s=1, c=9, so e.g. N_2+9=288+9=297=99*3. Each x_k=(alpha^k+alpha^-k)/2. At an odd prime p, if x_k is divisible by p, alpha^(2k)=-1 in the residue field. With the fixed first such positive index r and local rank 2r, x_k is divisible by p iff k/r is an odd integer; for those k, v_p(x_k)=v_p(x_r)+v_p(k/r) by the local lifting-the-exponent identity (unramified primes; finitely many ramified primes treated separately). This separates the first-rank clock from the subsequent Hensel depth. For primes dividing a fixed offset, or two x_{j±s} simultaneously, the fixed seam must be retained; there is no independent random valuation assumption.

## Why this matters
For any fixed block length the existing Pell construction defeats an O(N²) bound but not N^(2+epsilon). The theorem identifies an explicit moving scale of primes that still cannot supply that extra epsilon on the Pell ray. The unresolved arithmetic is what happens above that scale. It is a quantified partial result, not a closure of either upper-bound question.
