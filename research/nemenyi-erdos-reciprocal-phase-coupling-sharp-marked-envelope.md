# Reciprocal face phase coupling: sharp marked envelope and exact hyperbola obstruction

The [positive phase staircase](https://github.com/eliottcassidy2000/math/blob/09d4d177857d124cee6e05b742ec14a1b6c3aedc/research/nemenyi-erdos-reciprocal-face-finite-transfer-phase-staircase.md) and [negative-square early anchor](https://github.com/eliottcassidy2000/math/blob/53ef342d58a162fb556a1ee6ec39862be13af9a0/research/euclid-erdos-reciprocal-negative-face-phase-early-anchor.md) are the endpoints of a finite phase family. We determine its sharp phase-optimized marked power envelope at all noninteger horizons and the dependence between joint anchors. The marked lower submoment is not an upper bound on the actual arithmetic mean or a Haar maximum.

Let n=m+1>=4, fix an odd prime q>n such that q-1 is divisible by a sufficiently large power of 2 to make -1 a (2e)-th power for every 1<=e<=m-1. Concretely 2^(2+floor(log2(m-1))) divides q-1 suffices; such primes exist. Let T=q^(2k), choose any unit r mod T, and lift it by CRT to 1<=r<=MT with r=1 mod M, where M is a fixed product of primes <=n. Define

    b_i=(r+iMT)² (1<=i<=m), P=product b_i;
    offsets 0 and P/b_i.

Each b_i=Theta(T²) uniformly in r. Their pairwise gcd is 1: a shared prime divides (i-j)MT, but r is prime to MT and every prime dividing i-j is in M. The phase of the extra T-face is -r^(2(m-1)) because all nonzero sites equal r^(2(m-1)) mod T. All weights and square-packet support bounds of the earlier staircase apply.

For a subset S of j of the b_i, D_S=product b_i and define

    ell_j = least positive residue of -r^(2(m-1-j)) mod T.

The exact count of starts in the joint S,T packet on 1<=z<=Y is max(0, 1+floor((floor(Y/D_S)-ell_j)/T)). Thus phase is a function of size j, not the particular subset. The ordinary S count is floor(Y/D_S).

## One phase controls every other phase

Put a=ell_m=-r^-2 mod T, in [1,T-1]. For e=m-1-j>=0,

    a^e ell_j = (-1)^(e+1) mod T.

So the last proper-subset level j=m-1 always waits until T-1, regardless of phase. For e>=1, if a<=H1, ell_j<=H2 and H1^e H2<T-1, then:
- odd e: the only possibility is a=ell_j=1;
- even e: there is no possibility.

This is a strict simultaneous-early-anchor inequality, just the integer size of the signed residue. It demonstrates that different subset phases cannot be treated as independent early arrivals; the early anchor a=1 necessarily makes all even-e branches late. The boundary T-1 is included separately.

## Sharp power envelope over all phases

Let Y=floor(T^alpha) for positive noninteger alpha. The marked sum is the product of the n face-indicator factors, expanded as in the positive-phase result. The coefficients of S,T terms have size Theta(T^(m(j+1/2))), and of ordinary S terms Theta(T^(mj)). The mean divides by Y.

For 0<alpha<2m+1 let j=floor(alpha/2). All estimates below are uniform in r; the maximum is attained in exponent precision by an allowed phase.

* If 2j<alpha<2j+1 and j!=m-1, the maximum has exponent
      m(j+1/2)-alpha.
  There can be at most one early S,T anchor for size j, and choosing ell_j=1 makes it occur. This phase exists by the condition on q (also for j=m, e=-1). The exponent strictly exceeds the ordinary j background j(m-2), since m>=3 and alpha-2j<1. All smaller subsets contribute at most that background.
* If 2(m-1)<alpha<2(m-1)+1, the maximum exponent is instead (m-1)(m-2). The deterministic late phase at j=m-1 rules out the spike on the entire interval for every r.
* If 2j+1<alpha<2j+2, the maximum exponent is (j+1/2)(m-2) for j<=m. The count at size j is Theta(Y/(TD_S)) uniformly in phase, all higher subsets are absent, and all lower subsets have smaller exponents.
* For alpha>2m+1 the exponent saturates at (m+1/2)(m-2).

These bounds are exact for the marked submoment, including the single interval in which no phase can buy an early spike. The discontinuities at integer thresholds need the literal counts, because leading constants of D_S depend on the chosen representative. At n=5, the forbidden spike interval is alpha in (6,7), and the full-packet spike interval (8,9) has exponent 10-(alpha-8); the Haar exponent in T is 9. This refines the exact one-integer jump without implying a stronger arithmetic upper bound.

## Phase averaging and variance

Sample r uniformly from the units mod T, and measure at Y=HP, 1<=H<T (so the horizon is normalized by its own P). The full simultaneous packet term divided by its individual Haar value is

    Z=(T/H) * 1[a<=H].

This is exact for the marked expanded term: its coefficient cancels. The variable a is uniform over the negative squares among units, which are precisely one fixed set of (q-1)/2 residue classes mod q. Consequently

    p_H=Pr[a<=H]=H/T+O(q/T),
    E Z=(T/H)p_H, Var Z=(T/H)^2 p_H(1-p_H).

For H->infinity with H=o(T) and fixed q, the expectation tends to 1 while the variance is asymptotic to T/H and the median is zero for all sufficiently large T. Thus even ensemble averages can hide enormous finite spikes: the expectation is carried by rare physically early phases. More generally for e!=0, q>m means the image of the power map r^(2e) is determined already mod q, and the joint anchors lie in its fixed residue classes. The exceptional e=0 branch is exactly deterministic. This is an exact marked model, not an assumption of independent prime occurrence.

## Replay and archived structural connections

At q=17,T=289,n=5 every one of 272 unit phases and five size levels (1360 checks) passes a^e ell_j congruences; the counts of ell_j=1 at j=0,1,2,3,4 are 2,4,2,0,2. Ten strict product-cutoff cases pass as well.

- [Pell square prime-power clock and delayed lifts](https://github.com/eliottcassidy2000/math/blob/8cbe801a47a75d4252a65e59696523b2e9b30c7c/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md): observing the square loses the raw signed orbit, but the actual power phases have exact joint relations. Here one unit inverse reconstructs every subset phase.
- [Gilbreath exact extreme folds and residue-piece budget](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md): the least residue representative is an essential endpoint mark. Our spike-free interval comes from the exact T-1 representative, not the abstract existence of its class.
- [Erdős–Straus fixed-row simultaneous lifts](https://github.com/eliottcassidy2000/math/blob/8ea158c6390a49d667a430eb8957418519bde9fc/research/erdos_straus_fixed_row_numerator_periodicity_and_simultaneous_lifts_20261214.md): multiple arithmetic reads at the same marked row impose one common physical lift, rather than separately compatible classes. The signed hyperbola supplies an explicit obstruction before the product cutoff here.

The useful next comparison is partial prime-power packets rather than whole b_i, where the phase no longer depends solely on subset size. No full uniform moving-offset upper transfer is obtained.
