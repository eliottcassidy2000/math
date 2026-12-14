# Sparse Pascal quotients give polynomial color counts on the actual prime tape

This combines the [unconditional prime-sign template Hamming floor](https://github.com/eliottcassidy2000/math/blob/0698e030/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md) with a sparse quotient in the *sign tape* itself. It strengthens the [rare-filtered-bit count](https://github.com/eliottcassidy2000/math/blob/6442d9f70b6376bb79ca41f84619b384abad2b99/research/gilbreath_filtered_prime_parity_near_log_attained_zero_20261214.md) on sparse masks and supplies the conditional logarithmic bound for arbitrary masks via fixed-ratio windows. The polynomial claim here is unconditional. This is about parity, not positive integer-height runs.

Write \(x_i=(1-\chi_4(p_i))/2\) on the odd primes, and let \(Q\in\mathbb F_2[z]\setminus\{0\}\) divide \(1+z^D\). Set \(R=(1+z^D)/Q\) and \(W=|\operatorname{supp}R|\). Indices \(i\) of the filtered tape \(y=Q(S)x\) refer to starting coordinates. Put \(\beta=\sup_\rho\Re\rho\) for \(L(s,\chi_4)\).

**Unconditional polynomial floor.** Fix \(0\le u<v\le1\), \(0<\delta<v-u\) and \(\epsilon>0\). Uniformly as \(D\to\infty\) over
\[
 N^u\le D\le N^{v-\delta}
\]
and all such \(Q\), each bit occurs at least \(\gg_{u,v,\delta,\epsilon} D^{\beta-\epsilon}/W\) times among the output starts \([N^u,N^v]\). In particular one can replace \(\beta\) by \(1/2\) with no zero assumption. If \(W\) is large this numerical lower bound can be below one; use the existing [exact affine-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md) or the conditional bound below for more general filters.

**Conditional fixed-ratio and logarithmic floors.** If a mod-four zero attains \(\beta\), fix the \(C,c\) of the [fixed-ratio template theorem](https://github.com/eliottcassidy2000/math/blob/107536177798e07980a5313f349689808285cef7/research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md). In a consecutive-prime block in \([X,CX]\), when \(2D\le cX/\log X\), the number of each bit on the starts internal to the block is
\[
 \gg \max\{1,\ D X^{\beta-1}/W\}.
\]
In particular in any fixed power-rank band \([N^u,N^v]\), both bits occur \(\gg_{u,v,\delta}\log N\) times if \(D\le N^{v-\delta}\), with no restriction on \(W\). The extra hypothesis is on \(L(s,\chi_4)\), not \(\zeta\).

## Exact compression: keep a twisted period and count its sign errors

On any input word \(I\) of length \(M>D\), fix a proposed majority bit \(c_0\). Let \(E\) count the output positions \(Q(S)x\ne c_0\) calculated entirely inside \(I\). Write \(y=c_0+e\). For every \(i,i+D\) in \(I\),
\[
 x_{i+D}+x_i=c_0R(1)+R(S)e_i .
\]
Indeed \(\deg R+\deg Q=D\), so all the output starts and their underlying inputs used by the identity lie in the block. The twist bit \(c_0R(1)\) is fixed; a nonzero \(e_j\) can alter at most \(W\) shift comparisons. Repeat the first \(D\) sign bits with that exact twist (flip every other block if the twist is one). This gives an ordinary \(2D\)-periodic sign template. Along each forward chain of ranks modulo \(D\), a failed comparison can contaminate at most \(\lceil M/D\rceil\) entries of the template. A union bound over the failed comparisons therefore gives
\[
 \operatorname{Ham}(x,\text{sign template})\le \lceil M/D\rceil W E .
\]
There is no inverse-Frobenius estimate on the half-gap word, and no factor \(D\) for converting integrated gap errors into sign errors: the signed twist already encodes that conversion. For \(Q=1+z^D\) the quotient has weight one and one bad comparison halfway along a residue chain can indeed make order \(M/D\) errors, even for an optimally phased periodic template when the true chain has two equal runs of opposite bit.

## Insert the two different spectral inputs

For the unconditional assertion choose fixed \(A>1\) sufficiently close to one that \(A(v-\delta)<v\) and \((A-1)(1-\beta)<\epsilon/2\). Apply the suffix-robust version of the [sign Hamming theorem](https://github.com/eliottcassidy2000/math/blob/0698e030/research/gilbreath_prime_sign_hamming_distance_from_periodic_templates_20261214.md#robustness-after-an-arbitrary-polynomially-shorter-initial-segment) with period \(2D\), upper rank \(\lfloor(2D)^A\rfloor\), and left rank \(R_0\) chosen at the start of the band. We may take \(\kappa=1<A\) since \(R_0\le N^u\le D\), changing an endpoint by one if needed. This whole block lies in the band for large \(D,N\). Its Hamming floor is \((2D)^{A\beta-\eta}\), where \(\eta>0\) is fixed and small. Dividing by at most \(O(D^{A-1}W)\) yields \(D^{\beta-(A-1)(1-\beta)-\eta}/W\). Choose \(\eta<\epsilon/2\).

For the conditional assertion the fixed-ratio Hamming floor is \(\gg X^\beta/\log X\); use \(M\asymp X/\log X\) in the same transfer. It forces at least one rare bit even if \(W\) is huge. For the power-rank assertion pack disjoint fixed-ratio blocks inside a smaller interior power band with left exponent strictly between \(\max(u,v-\delta)\) and \(v\). The PNT places every block inside the desired prime ranks and ensures \(2D\le cX/\log X\) throughout. The count of disjoint blocks is \(\gg\log N\), and their counted starts are disjoint.

## What this says about Gilbreath rows

The parity of actual row \(h\) of the odd-prime half-gaps is \(Q(S)x\) with \(Q=(1+S)^{h+1}\), because integer absolute difference becomes XOR mod two. For \(D\) the next dyadic power at least \(h+1\),
\[
 W=2^{\operatorname{popcount}(D-h-1)} .
\]
At \(h=D-1\) this is 1. Each color therefore appears at least \(D^{1/2-\epsilon}\) times up to rank \((2D)^A\), unconditionally with \(A>1\) arbitrarily close to one (choose the Hamming error exponent accordingly). Likewise \(h=D-1-2^j\) gives \(W=2\) when \(0\le j<\log_2 D\). This pricing is distinct from the [half-gap-shift quotient](https://github.com/eliottcassidy2000/math/blob/86782e7e10beb235bd9b8f1b1746b7ed8b219965/research/gilbreath_sparse_quotient_two_color_floor_near_dyadic_rows_20261214.md), which includes an extra \(1+S\): it stays sparse on the different family \(h=D-2^j\). In particular going from odd to even depth can help one read and hurt the other. Neither parity certificate separates height one from height three. A power-band count also does not locate the colors in a specific growing odd-modulus collar.

The historical [curried Pascal zero-defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) provides the storage distinction: keep the correct phase as a boundary argument, then count only the paid edits before repeating it.
