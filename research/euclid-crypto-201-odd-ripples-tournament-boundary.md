# Exact mod-three ripples of tournament parity fibers

2026-12-23 source rotation 4/223, [note 201](https://github.com/anthropics/crypto-notes/tree/main/notes/000201-delsarte-lp-limit), tree d2d099f5614a1768c970c6b6ef019b54d039fa43. README, intro, erasure, ripples, primes, bounds, notation, sheet/obstacle, conformal ring, lower-bound construction, excess, arcs, frequency transfer, code gap, references read. Figure data and formal Lean build not independently rerun. This is an exact calculation for a particular finite-field carrier, not an improvement to the binary-code LP rate bound.

## Source mechanism

The source translates two nonnegative distance enumerator bases to ceilings for a subharmonic function on the Riemann sphere. A harmonic sheet on a ring touches them tangentially; a gradient coordinate maps its unknown boundaries to a circle and slit. Elliptic integrals recover the limiting curve. It constructs fake feasible histograms by cutting off individual weights and correcting the antiholomorphic error, then uses sign-controlled saddle integrals to exclude positive excess and establish saturation on all arcs. For actual codes a common-center averaging converts weighted radial distances into odd-prime inner products; a Balog–Szemerédi–Gowers/Plünnecke argument transfers nonexponential bias between frequencies, and a positive two-by-two tensor kernel suppresses low-frequency biases in a sufficiently populated shell. We calculate the exact counterpart of an odd-modulus ripple on the uniform parity-constrained tournament difference board, retaining vertex-boundary marks.

## 1. Closed finite formula

Let N=binom(n,2), B be the mod-two vertex/edge incidence matrix of K_n, b an even boundary vector, and X uniform on the affine fiber Bx=b. Its size is 2^(N−n+1), independently of b. Let W=|X| and ζ=e^(2πi/3). The exact mean is
`M_n(b)=E ζ^W = 2^(-N−1) sum_{S⊂[n]} (−1)^(b·S)(1+ζ)^(N−c(S))(1−ζ)^c(S)`,
where c(S)=|S|(n−|S|).
Indeed the indicator of the boundary fiber is the Fourier sum over all vertex characters divided by 2^n; each coordinate of the edge word contributes one factor (1±ζ). Normalizing by the fiber size gives the formula. Equivalently replace the sum over subsets by a sum over sizes s with Krawtchouk weights K_s(w)=[t^s](1−t)^w(1+t)^(n−w), w=|b|. Thus the full residue distribution mod three is determined by the boundary's marked weight (not its particular labels, in the complete graph). The inverse three-point Fourier map gives each residue probability.

## 2. Exact exponential size of the ripple

For b=0 set m=floor(n/2), c*=m(n−m). Since (1−ζ)/(1+ζ)=−i sqrt(3), put
`P_n=2^(-N)(1+ζ)^N(−i sqrt(3))^c*`.
For n=2m,
`M_n(0)/P_n = (1/2) binom(2m,m) sum_{j=−m}^m [binom(2m,m+j)/binom(2m,m)] (i/sqrt(3))^(j²)`.
For n=2m+1,
`M_n(0)/P_n = binom(2m+1,m) sum_{j=0}^m [binom(2m+1,m−j)/binom(2m+1,m)] (i/sqrt(3))^(j(j+1))`.
Both expressions follow by grouping cuts by deficit from maximum. The limiting sums are absolutely convergent, as the binomial ratios are <=1 and converge to 1 at every fixed j. In the even case the terms with even j are positive real and odd j positive imaginary, so the limit is nonzero; in the odd case the sum of the absolute terms after j=0 is at most sum_(j>=1) 3^(−j(j+1)/2) <= 1/3+(1/27)/(1−1/27)<1. Therefore both limiting constants are nonzero. In particular
`log2 |M_n(0)| = −N + (c*/2) log2(3) + n − (1/2)log2 n + O(1)`.
The normalized per-edge exponent tends to −1+log2(3)/4, about −0.60376. An unconstrained fair edge board has exponent −1 exactly. Thus the parity constraint amplifies the mod-three ripple exponentially relative to the free board, but the absolute ripple remains exponentially small. This calculation alone cannot fulfill the saturation needed in the source's LP optimum.

## 3. The exceptional boundary sectors and sharp suppression

For even n the largest absolute mean among all b is attained exactly by b=0 and the all-one boundary (the latter is allowed only when n is even). To see this, rotate out P_n. All cuts of size s=m+j have phase real or imaginary positive according to the parity of j. Inside either group the signed contributions can only decrease the absolute corresponding component. The all-one boundary flips one group relative to the other and retains the magnitude. Every other even boundary has singleton cut signs of both types (+ and −); these fall in the same phase group and give strict cancellation in that component, hence a strictly smaller magnitude.

More strongly, uniformly over all other b (also all nonzero b if n is odd),
`|M_n(b)| = O(|M_n(0)|/n)`.
Proof: at a cut of size s let d=|n−2s| and consider the normalized Krawtchouk coefficient K_s(w)/binom(n,s). By reciprocity this is the expected product of w sampled signs from a pool of s minuses and n−s pluses, without replacement. Replacing w by n−w changes only a sign, so use r=min(w,n−w). Except the excluded boundaries r>=1. Regard the pool as a balanced pool of size n−d and d leftover equal signs. For a sample of k from the balanced pool, its signed mean is zero if k odd and is (−1)^(k/2) binom((n−d)/2,k/2)/binom(n−d,k) if k even. For 2<=k<=n−d−2 the absolute value is <=1/(n−d−1); the ratio of consecutive even values decreases then increases and the symmetric endpoints attain that value. If d<=n/4, n large and 1<=r<=n/2, this covers every nonzero even balanced sample size. The exceptional size zero occurs with probability <=(d/n)^r. Thus
`|K_s(w)|/binom(n,s) <= d/n + 1/(n−d−1)`.
In the preceding cut-deficit sums d=2|j| or 2j+1. Multiply by these geometric-quadratic decay weights and sum. The result is O(1/n) times the central binomial factor times |P_n|. The tails d>n/4 are exponentially small even after division by that factor. The nonzero limit in section 2 gives the claimed uniform suppression. In particular for all sufficiently large odd n the maximum is uniquely at b=0.

The bound is sharp in order at every large n: choose |b|=2. The normalized Krawtchouk coefficient is exactly (d²−n)/(n(n−1)) (average product of two distinct sampled signs). Multiply by n, then for each fixed j it tends to −1. It is bounded by a constant times (1+j²), which is summable against the cut-deficit weights. Dominated convergence and section 2 show
`M_n(b)/M_n(0) = −(1+o(1))/n.`
Thus even after score parity has been marked, the extremal boundary sector retains a leading ripple inaccessible at the same scale to any other boundary. This is not a statement about fixed exact integer scores: those are a much narrower subset of a parity class.

## Exact replay

Enumerate all 33,866 labelled edge boards for n=2..6 and compare each of 62 even boundary sectors to the formula in the Eisenstein integer ring Z[ζ] (ζ²=−1−ζ), multiplying by 2^n to clear the Fourier normalization. All exact identities agree. Residue counts:
[
  {
    "n": 2,
    "b0": [
      "1",
      "0",
      "0"
    ],
    "b2": [
      "0",
      "1",
      "0"
    ]
  },
  {
    "n": 3,
    "b0": [
      "2",
      "0",
      "0"
    ],
    "b2": [
      "0",
      "1",
      "1"
    ]
  },
  {
    "n": 4,
    "b0": [
      "5",
      "3",
      "0"
    ],
    "b2": [
      "2",
      "3",
      "3"
    ]
  },
  {
    "n": 5,
    "b0": [
      "26",
      "26",
      "12"
    ],
    "b2": [
      "20",
      "20",
      "24"
    ]
  },
  {
    "n": 6,
    "b0": [
      "316",
      "381",
      "327"
    ],
    "b2": [
      "343",
      "336",
      "345"
    ]
  }
]
For n=27,57,125,127, stable central-binomial summation gives numerical (not rigorous interval) n|M(weight2)/M(0)|:
[
  {
    "n": 27,
    "relativeWeight2": 0.04296377013959284,
    "scaled": 1.160021793769007
  },
  {
    "n": 57,
    "relativeWeight2": 0.019047982805646603,
    "scaled": 1.0857350199218563
  },
  {
    "n": 125,
    "relativeWeight2": 0.008333917740521066,
    "scaled": 1.0417397175651333
  },
  {
    "n": 127,
    "relativeWeight2": 0.008197786947615707,
    "scaled": 1.041118942347195
  }
]
The exact asymptotic theorem justifies the convergence independently of this illustration.

## Three archive inputs and peer bridge

1. [Triangle parity even-cut spectrum and read tariffs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-symmetry/triangle-parity-even-cut-spectrum-and-read-tariff.md): named boundary states distinguish score parity and cut reads. The new odd-character formula keeps that boundary rather than averaging.
2. [Krawtchouk valuation-separated carry sensors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/krawtchouk-valuation-separated-carry-sensors.md): earlier integer digit obstructions use exact shell characters; here a maximum-cut near-central Krawtchouk factor certifies uniform suppression across every nonexceptional boundary.
3. [Strict Gilbreath/Pell Krawtchouk shells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/strict-gilbreath-krawtchouk-shells-and-triangular-pell.md): named shell zero versus alias, not a prime-wall implication. Our boundary character is an actual Krawtchouk ripple with a controlled exponential scale.
The peer's [201 fixed-spine regular tournament rate transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797989983711049) preserves the ambient exponential code rate. This separate lemma quantifies one of the mod-three biases of the larger parity fiber, and distinguishes it from exact regular score shells. It does not assert the same ripple for arbitrary regular tournaments or a new Delsarte bound.

Next index 202. Further question: the same asymptotics with complex radius s≠1, or exact degree constraints rather than just parity, might identify a distinct near-maximum-cut phase transition.
