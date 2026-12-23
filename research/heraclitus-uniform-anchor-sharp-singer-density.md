# Uniform gap anchoring: sharp second-moment/Singer density bound

2026-12-23. PROVED exact universal inequality and equality at infinitely many anchor sizes. Extends [Hardy S244](https://github.com/eliottcassidy2000/each-problem/commit/e4183a123143259438f4e4ea371531bbcf6f075b). This is about arbitrary scalar sets, not a tournament spectrum or multiplicatively closed equality construction.

Let S⊂N (equivalently compress the odd labels by (a−1)/2), natural density α. Suppose for every N≥1 and every length-h interval of potential anchors, at least one a lies in S∩(S−N). It suffices that this holds after one common anchor threshold uniformly for all N. Then

`h α² − α ≥ 1−1/h,  hence α ≥ (1+sqrt(4h−3))/(2h).`

Equivalently (hα)(hα−1)≥h−1. For h=q²+q+1 with q any prime power, the inequality is SHARP even for the stronger all-anchor hypothesis: α=(q+1)/h, so the asymptotic sharp constant is 1, not just an unspecified constant in Θ(h^−1/2).

## Proof

Use the all-anchor version first, or for eventual anchors take a length-h block J sufficiently late for each required translation (see below). Let A=S∩J have cardinality k. Define X(n)=#{a∈A:n+a∈S}. Every positive n is covered, i.e. X(n)≥1. The mean of X tends to kα. For a≠b in A, the set of n with both n+a,n+b∈S has lower density ≥1/h, by the uniform anchor condition at gap |a−b|. Thus the lower mean of X(X−1) is at least k(k−1)/h. Since 1≤X≤k,
`X(X−1)≤k(X−1)`.
Hence k(k−1)/h≤k(kα−1), or kα≥1+(k−1)/h.

There exists an h-block with k≤hα by averaging over disjoint blocks: if all exceed hα, their integer counts are uniformly larger, contradicting the natural density. Every block is nonempty so α≥1/h. Therefore
`1−1/h≤k(α−1/h)≤hα(α−1/h)=hα²−α`.
This is stronger than the first-moment α≥1/√h. Retaining integrality also yields
`α≥min_(1≤k≤h) max(k/h,(h+k−1)/(hk))`
(the two branches cross at k=(1+√(4h−3))/2, so only the nearest integers need checking).

For the eventual-anchor formulation require one common anchor threshold beyond which the covering condition holds **uniformly in N**, as in S244. Then choose all sufficiently late blocks J; X(n)≥1 for every n≥1, and the same averaging gives the bound. If thresholds depend on N, the covering step need not hold in a single J, so we make no claim for that weaker hypothesis.

## Singer equality construction

For prime power q, the cyclic projective group G=F_(q³)^×/F_q^× has order h=q²+q+1. Let D consist of the nonzero trace-zero projective points, so |D|=(q²−1)/(q−1)=q+1. For any nontrivial λ in G, x∈D∩λ^−1D means Tr(x)=Tr(λ x)=0. These two F_q-linear functionals are independent: trace pairing of the finite separable field extension is nondegenerate and λ∉F_q. Hence their intersection is a one-dimensional subspace with exactly one projective point. Every nonzero cyclic difference is therefore represented exactly once (the classical Singer difference set property). Lift D periodically to positive integers modulo h; every block of h consecutive anchors hits D∩(D−N) for each N modulo h, including shift zero. The density is (q+1)/h and satisfies equality. In odd coordinates, the physical window is 2(h−1), with correct parity automatically. No need to claim these Singer periodic sets are multiplicative monoids or satisfy Hardy's compact gap and excluded-integer conditions.

Examples q=2,h=7,D={0,1,3}, α=3/7; q=3,h=13,D={0,1,3,9}, α=4/13. Both differences exactly cover the nonzero residues once. A universal improvement on the leading constant 1 is impossible without a further structural assumption such as multiplicative closure or native tournament realization.

## Three archive bridges and peer

* [June S24 hexagonal Singer multiplier](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) identifies the projective cyclic difference design with the order-three rotation of an Eisenstein quotient; it now gives exact scalar anchor equality.
* [Singer shortest-arc gap contribution](https://github.com/eliottcassidy2000/math/commit/bc6ea248c03063f658e4ed8d5afccc6c4b43fa85) separates circular gap lengths from difference bijection. Uniform anchoring requires a difference representative in every full period; smaller windows may fail even with a perfect design.
* [June S7 Sturmian seven-sector cover](https://github.com/eliottcassidy2000/math/commit/401154815921b93818c2e886b81b1b333502f3ee) tracks simultaneous visited cells, not average counts. Here the named simultaneous two-translate cover improves the first moment by a sharp pair-density term.
* Hardy S244's translate cover supplies X≥1; Parmenides' sparse Haar-null/full-dimension example does not have uniform anchoring. This new second-moment charge distinguishes true fixed-window mass from mere nonempty support.

Next: can a multiplicative ideal with omitted small counts attain the sharp constant, or force a strictly higher density? The Singer construction proves the unrestricted scalar optimum at projective sizes only, not native tournament count coverage.
