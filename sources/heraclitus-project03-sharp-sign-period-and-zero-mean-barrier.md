# The Skolem sign clock is exactly twice the zero clock

Let `L(d)=lcm{p^a: φ(p^a)≤d}` for d≥2, with L(d)=1 at d≤1. The [all-order zero-period result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40933344deaa2f1a3c44918e54a79181a6b13cb4/sources/heraclitus-project03-sharp-uniform-skolem-period-all-orders.md) has an exact **sign** counterpart:

- For every rational recurrence of order at most d whose nonnegative indicator is eventually periodic, 2L(d) is an eventual period. It is the least universal period for such indicators, and also for eventually periodic three-valued sign streams. At order zero the identically zero sequence is constant, so the least period is 1; the factor two at order one is sharp.
- After splitting by 2L(d), if a nonempty class has no positive-real term at its highest modulus and highest polynomial degree, it has **both** positive and negative terms with positive lower density on every further arithmetic progression. This is a useful obstruction even without any eventual-periodicity promise.

These are assertions about periodic sign streams, not a claim that every recurrence has periodic signs or that all positive-mean classes eventually keep one sign.

## Exact source edge

The released [M35734:95–112](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35734.lean#L95-L112) groups equal powered bases while retaining the translated coefficient polynomials. Then [M34456:298–319](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean#L298-L319) keeps a separate parity coordinate in the Laurent representation, using indices `2*(L*q+r)+ε`. [M48845:115–147](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M48845.lean#L115-L147) separately uses arbitrarily late negative witnesses to rule out ultimate nonnegativity. The [pinned reading edition's stable-class discussion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md) traces those steps. This note extracts a different, two-moment criterion from the grouped expansion; it does not replace the source torus-elimination step, verify a Lean edit, or compute an effective preperiod.

## The two moments do not need a full torus parametrization

Fix one residue modulo P=2L(d) and group the sequence there. After ignoring any initial zero-root transient, write the grouped class as an exponential polynomial with distinct bases β_j and nonzero coefficient polynomials. If it is empty, the residue is identically zero. Otherwise put ρ=max |β_j| and e=max polynomial degree among the bases of modulus ρ. Divide the m-th class term by the positive number ρ^m m^e. Then

    v_m = Σ_j c_j λ_j^m + o(1),    λ_j=β_j/ρ,

where j is restricted to the top modulus and degree, and c_j are the nonzero leading coefficients. The real numbers v_m have asymptotic absolute bound A=Σ|c_j|. The grouped bases have pairwise non-torsion ratios. Moreover, the only possible root-of-unity λ_j is 1: if β_j=α_j^(2L) has torsion phase, then α_j/conj(α_j) is torsion. Both roots are present in the rational characteristic field, so their ratio is killed by L. Thus α_j^L is real and its square is positive.

On **every** further progression m=a+bk, b>0, ordinary geometric sums give

    Cesàro mean(v) = c,   Cesàro mean(v²) = S=Σ_j |c_j|²>0,

where c is the leading coefficient of λ_j=1, or zero if absent. The second identity uses real v and the vanishing mixed means of λ_i conj(λ_j) at every nonzero power; the o(1) term is harmless by boundedness.

If c≠0, any eventually one-sided further progression must have the sign permitted by c. If c=0, then along each further progression the average of |v| has liminf at least S/A from `v²≤(A+o(1))|v|`. The positive and negative parts of v therefore each have average liminf at least S/(2A), using mean(v)=0. Since each term is at most A+o(1) in magnitude, the lower density of each strict sign along that progression is at least **S/(2A²)**. This provides arbitrarily late witnesses of either sign without asserting an effective first witness or subsequence density on the full source family.

Now suppose the nonnegative indicator has an eventual period T. The refinement by lcm(P,T) forces each further class inside a P-residue to be eventually one-sided. A nonempty P-residue cannot have c=0. If c>0, every further residue is eventually nonnegative; if c<0 all are eventually strictly negative. There are finitely many such refinements, so the entire P-residue eventually has that indicator bit. For the three-valued sign sequence the same proof applies, or combine the negative/nonnegative period with the known zero period L(d).

## Sharpness and the extra dyadic bit

The odd prime powers in L(d) are forced already by the trace differences in the [zero-period proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40933344deaa2f1a3c44918e54a79181a6b13cb4/sources/heraclitus-project03-sharp-uniform-skolem-period-all-orders.md). For an odd q=p^a, C_q(n)−C_q(n+p^(a−1)) has one strictly negative residue `−p^(a−1) mod q`, so its nonnegative indicator has least period q.

The integer order-two sequence (1+i)^n+(1−i)^n has nonnegative-indicator period eight, with strictly negative residues 3,4,5 mod 8. Yet its zero indicator has period four. Let 2^a be the largest dyadic factor of L(d), so d≥2^(a−1) and a≥2. Stretch this order-two example by inserting 2^(a−2)−1 zero terms between consecutive original terms. The resulting recurrence has order at most 2^(a−1), because its generating function is obtained by the corresponding monomial substitution. Its negative indices are all on one stretched residue, so any eventual period is divisible by the stretch factor; after dividing by that factor it must be a period of the old indicator. Thus the least period is 2^(a+1). At d=1 use (−1)^n.

Combining the independent witnesses gives 2L(d). In particular, the uniform zero and conditional sign periods at orders six and seven are 2520 and 5040. The clock distinction here is between a vanishing read and its retained sign, not between two versions of a numerical search bound.
