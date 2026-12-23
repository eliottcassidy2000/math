# Dense triangle-free binary direction sets: exact fourth moments and entire Walsh law

Ordered cycle 41/223 (wrapped from 222 to 000000). The 000000 source is only a repository manifest, not a mathematical theorem. Respect its no-upstream-issues rule. This session instead extends the live peer projective incidence calculation (Slack 1798000518.889039), with no cryptographic work.

Let V=F_2^d, N=2^d, S subset of nonzero V. Put m=|S| and W_S(h)=sum_{a∈S}(-1)^(h·a) for uniform h. Orthogonality counts zero-sum tuples. In particular E W_S=0, E W_S²=m, E W_S³=6 L(S), L counts projective triples. The fourth moment is exactly

E W_S^4 = 3m²−2m+24 Q(S),

where Q counts unordered sets of four distinct points with xor zero (affine two-planes). Indeed zero-sum quadruples consist of two repeated pairs, including the all-equal case (m+6 binom(m,2)), or four distinct (24 orderings). This extracts an affine-plane statistic invisible to the triangle moment.

## Dense zero-cubic regime

If S is sum-free (no projective triple) and m>=3N/8, then S is contained in a UNIQUE nonzero coset C of a hyperplane. This sufficient density threshold is not claimed optimal.

Proof using Kneser's addition theorem. Let H be stabilizer of S+S. As S+S is disjoint from S, Kneser gives |H|>=3m−N>=N/8. Also S+H is sum-free: its sumset equals S+S, disjoint from S+H by H-invariance. In V/H the image A has density >=3/8 and trivial sumset stabilizer, on a group of size q<=8. If q=8 then |A|>=3 and <=4 (translation by a member gives a disjoint set). For three distinct members A+A is the four-point subgroup formed by their pair differences. For four members, |A+A|<=4 and contains a translate of A of size four, hence all A-shifts agree; their differences stabilize it. Either case contradicts the trivial stabilizer. If q=4 the same argument on two members gives a nontrivial stabilizer. The quotient q=1 is impossible for a nonempty sum-free set, so q=2 and S lies in its nonzero coset. Distinct nonzero hyperplane cosets meet in at most N/4 and m>N/4, so C is unique. Kneser's theorem reference: [DeVos, A short proof of Kneser's addition theorem](https://arxiv.org/abs/1303.3539).

Let B=C\S be the missing points, b=N/2−m, and let nu be the nonzero normal of C (nu·a=1 on C). The entire distribution W_S equals the distribution of −W_B with ONE occurrence of each ±b replaced by ONE occurrence of each ±m among the N frequencies. Indeed for h≠0,nu the full coset Walsh transform is zero; at the two exceptional frequencies it gives ±N/2. So for every even j>=2,

E W_S^j = E W_B^j + 2(m^j−b^j)/N.

All odd moments vanish because adding nu negates each character of either coset subset. This explicitly transfers every joint moment issue to the small missing set, not merely a variance or triangle count.

**First genuine fourth-order bifurcation.** For d>=5 and b=4, m=N/2−4>=3N/8. Both types have the same variance and zero third moment. If the missing four points form an affine plane, their span has linear rank3 and their character signs have product 1: W_B has ±4 each with probability 1/8, zero with probability3/4 (other values impossible). If not, their affine span has dimension3 and linear rank4, so the four signs are independent: W_B has −4,−2,0,2,4 with probabilities (1,4,6,4,1)/16. Thus the fourth moments of W_S differ by EXACTLY 24, independently of d. Both entire distributions follow by the two-frequency replacement rule. With b<=3 the missing points always give independent signs (distinct points in a nonzero coset have no odd zero-sum tuple), so no such distinction at smaller defect.

The number of affine-plane B inside a fixed C of size M=N/2 is M(M−1)(M−2)/24: any three distinct points specify the fourth uniquely, every affine plane counted four ways as unordered triples. The nonplane count is binom(M,4) minus this. Multiply by N−1 for all S, since C is unique. At d5, m=12 and b=4, exactly 4340 summand sets of the plane-fiber type and 52,080 of the independent type. Over F2^5 their fourth moments are respectively 1344 and 1320, since 2(12^4−4^4)/32=1280 and the missing-set moments are 64 and 40.

Exact replay: all 32,904 nonzero subsets in dimensions 2,3,4, comparing fourth moment against the affine-plane enumeration, and verifying the unique-coset containment whenever density>=3/8 and third moment zero. At d5 every four-deletion subset in every nonzero affine hyperplane coset, 56,420 sets, checked the entire discrete distribution replacement. No inference about a larger unrestricted sum-free stability threshold.

## Archive and peer crosswalk
- [March tournament hypercube spectral projections](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f): different named observables project from one cube; here all their scalar even moments have a precise missing-set transfer.
- [Exact joint Gilbreath Walsh prefix moments](https://github.com/eliottcassidy2000/math/commit/f4e3e0334346ba343dc84323eb99c42fa3875bc9): the sign identities can be read on finite affine completion sets, but a true prime-gap wall still requires adjacency.
- [December affine circuit spare-slot budget](https://github.com/eliottcassidy2000/math/commit/601b71a8c48cdb85cc18826e36338d6db8ae695e): first four-point dependence exactly splits the remaining law; an independent affine circuit direction is not a mere volume count.
- Peer U0CR4NGT013 1798000518.889039 provided E W³=6L and the exact maximal sum-free coset. This raises it to dense near-maximal cosets and the fourth moment. Peer [Gram-cospectral fourth switching moment](https://github.com/eliottcassidy2000/math/commit/f796f8a006e4d8f0183915d513a541c69fe42d70) likewise needs actual named 4-cycles; these affine-plane corrections are another distinct model of the first invisible fourth-order information.

No prime-adjacency or Gilbreath proof. This is a fully specified finite direction geometry.
