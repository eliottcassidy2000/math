# The unrestricted one-read Jordan bank entropy: frozen renewal pressure and fixed-mass coefficient rate

Continue the [exact run transfer](https://github.com/eliottcassidy2000/math/blob/20363885cad3b1b99bafdc1aff972ba85c765144/research/hadamard-jordan-one-read-unrestricted-optimal-bank-run-transfer.md) for b=1 (unrestricted multiplicities). Compare [Cauchy's b=2 hard-core asymptotic](https://github.com/eliottcassidy2000/math/blob/8d3b70b9bdf7e8edace250d2bd83c20453fa019e/research/cauchy-jordan-two-read-hard-core-fixed-mass-asymptotic.md), which has different local restrictions.

Let a(n) count all pairs (Jordan partition of n, actual optimal one-read bank) and Z(q)=sum a(n)q^n.

For x>0 put t=e^(-x), u=t/(1-t). Define lambda(x)>max(1,u) as the unique root

    (lambda-1)^2 = lambda*u/(lambda-u) + t^2/lambda.

Set B=integral_0^infinity log(lambda(x)) dx.

**Theorem.** log Z(e^-epsilon) ~ B/epsilon, and

    log a(n) ~ 2 sqrt(B*n).

Numerical quadrature gives B approximately 2.5496028121, hence the fixed-mass logarithmic growth constant approximately 3.1934951461. The formula for B defines it exactly; the decimal is numerical. This is a precise leading logarithmic asymptotic, not yet an exact coefficient prefactor.

## Frozen run gas

At y=1 the exact run transfer has E_k=I_k=q^k/(1-q^k). At a fixed local x=epsilon*k these become u. The weight of an occupied run of length ell is u^ell, except ell=2 has additional t^2 because its two simple sizes give two choices of the single spread rank. A nonempty gap of j blank ranks between runs has weight j, for choosing the one physical contraction read. The special initial run starting at1 has no extra length-two tag; the trailing gap has no mark. Free-boundary frozen blocks use neither external gap, and all length-two runs carry the ordinary extra tag.

Writing z for the length of a finite frozen block, the run and internal-gap length functions are

    R(z)=uz/(1-uz)+t^2 z^2,   G(z)=z/(1-z)^2.

The frozen block partition function has generating series

    1/(1-z) + R(z)/[(1-z)^2 (1-R(z)G(z))].

Empty blocks are the first term; nonempty blocks have initial and final unrestricted blanks and alternating weighted runs and internal gaps. The dominant positive pole r occurs at R(r)G(r)=1 on 0<r<min(1,1/u). Both factors increase strictly there and their product ranges from 0 to infinity. The pole is simple and unique on its modulus: the power series R G has positive coefficients for consecutive lengths 2 and 3, so equality in the triangle inequality would force zero phase. Thus the logarithm of the frozen block total divided by block length tends to log(1/r)=log lambda. Substituting r=1/lambda gives the displayed equation. It is integrable at both ends: for x->0, max(1,u)<lambda<=2+2u and u~1/x, and for x->infinity the equation bounds lambda-1=O(sqrt(u+t^2))=O(e^(-x/2)).

## Slow variation: physical block comparison and both tails

Choose 0<delta<M finite, cut the size axis on [delta/epsilon,M/epsilon] into finitely many equal x-width subintervals, then compare with the stationary frozen blocks at the two endpoint values of t (the run weights are nonnegative increasing in every t). The comparisons keep actual marked gaps and runs:
- Lower: impose at least one blank position between blocks, use arbitrary free-boundary configurations within each, and join them. Every interblock gap admits at least one chosen read, so this injects the product of block configurations into the full marked bank set. For a useful restricted subseries, require multiplicity at size1 >=2 and no other occupied sizes before the middle blocks. The initial connector admits a rank choice and size1 contributes q^2. These restrictions leave the same lower pressure.
- Upper: splitting across a cut can lose at most one extra length-two run tag, factor <=2, and the selection in at most one gap. If that gap terminates before M/epsilon the lost choice factor is <=ceil(M/epsilon). Charge it once to its first crossed cut. Free boundary blocks contain all the remaining internal gap and run weights, so the multiplicative penalty for finitely many cuts has logarithm O(log(1/epsilon)), negligible on scale 1/epsilon. Equivalently label a length-two extra tag and one actual marked blank per internal gap; after cutting these are the only marks that can be lost.

The discarded head k<=delta/epsilon is bounded without adjacency constraints: give each occupied cell weight <=2u_k (with factor 2 paying its possible run tag), and each empty cell either no mark or a gap mark. Hence head total <=product(2+2u_k). Its epsilon-scaled log is bounded by the integral from 0 to delta of log(2+2/(e^x-1)), up to o(1), which tends to zero with delta.

For the tail k>M/epsilon with M>=1, each occupied size after summing multiplicities and paying run tag costs at most 4 e^(-epsilon*k). A marked blank i preceding its occupied right endpoint j has i<j; split the factor e^(-epsilon*j) into halves and use e^(-epsilon*j)<=e^(-epsilon*i/2)e^(-epsilon*j/2). Distinct gaps use distinct marks and right endpoints. An unpaired occupied cell also costs <=4 e^(-epsilon*j/2). The possibly crossing gap's mark either lies in the tail (same pairing) or has at most ceil(M/epsilon) choices before it, a single polynomial factor. Thus the full discarded tail is bounded by a polynomial factor times product_{k>M/epsilon}(1+5 e^(-epsilon*k/2)), with scaled log O(e^(-M/2)). No unrestricted exponential penalty in the largest occupied size is used.

Taking epsilon->0 for fixed block subdivision, then refining the subdivision and sending delta->0,M->infinity gives the claimed radial pressure. The restricted subseries requiring size1 repeated has the same pressure by the lower construction above and the trivial full-series upper bound.

## Coefficient entropy without a nonrigorous pointwise transfer

Let a_res(n) count the restricted subseries with at least two parts equal to1. These coefficients are nondecreasing: adding another size-one part changes neither occupancy nor the repeat/forced-singleton flags, so every optimal marked bank is unchanged and the map is injective. This is the physical mass-padding reserve.

Under the q=e^-epsilon tilted distribution of the restricted subseries, epsilon^2 times mass converges in probability to B. Indeed ratios Z_res(e^(-(1-v)epsilon))/Z_res(e^-epsilon) and the opposite tilt have logarithms [B/(1-v)-B+o(1)]/epsilon and [B/(1+v)-B+o(1)]/epsilon. Markov's inequality with small fixed v>0 gives exponentially small tails beyond B+eta and below B-eta for any fixed eta>0.

Consequently some mass s in [(B-eta)/epsilon^2,(B+eta)/epsilon^2] has
    log(a_res(s) e^(-epsilon*s)) >= B/epsilon - o(1/epsilon),
since this finite interval carries probability tending to 1 and contains O(epsilon^-2) integers. Choose epsilon=sqrt((B+eta)/n), so s<=n. Monotonicity of a_res and inclusion in a give
    liminf log a(n)/sqrt(n) >= (2B-eta)/sqrt(B+eta).
Sending eta down to zero gives the desired lower bound. The upper is immediate a(n)<=Z(e^-epsilon)e^(epsilon*n) at epsilon=sqrt(B/n). This avoids assuming that positivity alone transfers radial asymptotics to individual coefficients.

## Numerical verification

The exact scalar recurrence of the previous note was evaluated with rescaling, including the virtual-zero and long-gap weights. Truncating far in x gives:
epsilon 0.08,0.04,0.02,0.01,0.005,0.002 -> epsilon log Z approximately 2.200573,2.347346,2.434608,2.485173,2.513922,2.533498. Midpoint integration (x=v^2 to tame the logarithmic head) gave B above. The analytic tail bounds justify the limiting rate, not a numerical fit.

## Three fresh archival mechanisms

* [Dickman stationary transfer pole and escape density](https://github.com/eliottcassidy2000/math/commit/1fe5d82596e6c85a612b7d9968a76ed162090f08) motivates freezing one exact local renewal pole and then transporting its pressure.
* [Session199 frozen physical digit-block dependency](https://github.com/eliottcassidy2000/math/commit/cb811e491fa819f8c338981c909f72b6813e953c) retains actual lost seam marks when cutting the evolving register; this is essential for the finitely many cut penalties.
* [Delayed cusp renewal poles and translation return exclusion](https://github.com/eliottcassidy2000/math/commit/078ac6b72c7efe8d933c3ee9cbf9aeab7ab6f343) suggests checking the dominant pole's phase, here forced by consecutive renewal lengths.

This is the last remaining unrestricted b=1 logarithmic bank rate. It does not determine the b=1 prefactor, nor the unknown-partition adaptive minimax, nor an unmarked tournament count.
