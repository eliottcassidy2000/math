# The full sparse diagonal response of a random Ferrers tile

The [central one-hot law](slack_seminar_ferrers_one_hot_central_pair_20261210.md) separates a persistent odd center from a rare even pair. The complete limiting response is also tractable: it is a two-wing marked process with an exact rational recurrence. This yields two different sparsity laws. A very *remote* active site has geometric probability, while having *many* active sites at any distances is quadratically exponential in their number.

Fix q>2. Use a uniform strictly upper tile over F_q, and take the response to its prescribed diagonal on (F_q^×)^n to be the conditional mean completion kernel count (equivalently its affine rescaling in the [Ferrers correction](slack_seminar_ferrers_histogram_inverse_moment_fluctuation_20261210.md)). A site is called active when that function actually depends on its diagonal value. The restriction q>2 ensures distinct allowed values. Results concern the marked tile. Write a≥0 for a fixed central imbalance: n=2m−a, reference m, with cut after m−a rows. The usual central choices are a=0,1.

## An exact sampler, including colors and coefficients

First draw the limiting larger-side central nullity h from its (m−a)×m rank law. Conditional on h, start independent wings with dimensions h on the right and h−a on the left. At a wing step of current dimension s draw independent uniform forms ℓ,β and pass to ker ℓ∩ker β. The user-selected nonzero diagonal value d appears in this step's test as ℓ=1, β=−d. This is the off-diagonal version of the [two-form sampler](shannon_ferrers_atom_sign_exact_two_form_recursion_20261210.md): the term dℓ translates the second form, without changing the retained kernel. With a=0,1 the central sites coincide with the two middle sites or the single right middle site as usual.

An active site is exactly a pair with ℓ≠0 and β=λℓ with λ≠0. It has favored value −λ. A rank-two pair responds with exactly the same solution count for every diagonal value; a pair with ℓ=0 or β=0 cannot generate a nonconstant response on the allowed colors. For an active site at effective depth k (step j=k on the right, j=k−a on the left), the coefficient of its one-hot term in the normalized correction is q^(k+s−1). Thus the process samples not just the support but every coefficient and assigned color. The active set and all these coefficients are independent of the uniform favored colors once the structure is fixed: at any rank-one active transition the slope λ runs uniformly over F_q^× independently of its kernel. The same color symmetry holds even at finite n: independently scaling upper-tile rows preserves all cut ranks and resizes each favored diagonal color by its own row scale.

To justify this joint limiting sampler for all fixed windows, use the uniform central kernel generator as in the two-form proof. On the surviving subspace at a given site, restriction to the later coordinates is injective unless the subspace contains the current coordinate basis vector. For a fixed window the excluded probability tends to zero at each fixed central rank. Thus the newly exposed off-diagonal row yields a uniform form β independently of the coordinate restriction ℓ, before any diagonal is chosen. The coordinate forms themselves have their uniform independent limits by the random-generator coupling. The reflected left side is independent conditional on rank since the two central kernel subspaces are. Truncating the record outside any growing central window changes the support with probability tending to zero, uniformly in m, by the geometric one-site bound in the central one-hot proof. Hence the whole finite active record converges in total variation in the centered position lattice.

Write H_s(z) for the probability generating function of the number of active sites in a wing started at s. Then

    H_0(z)=1,   H_1(z)=[2+(q−1)z]/(q+1),
    (q^s+1)H_s(z) = [2+(q−1)z]H_(s−1)(z)+(q^s−q)H_(s−2)(z)  (s≥2).

For (positions, heights, colors), first wait an independent geometric time with failure probability q^(−2s) at each positive state s. On the first nonzero pair choose from three cases: inactive drop by 1, active drop by 1, inactive drop by 2, in relative proportions 2 : (q−1) : (q^s−q). Retain the waiting times for the positions; at any active step choose a uniform nonzero color. Conditional on h, the full count N has generating function H_h(z)H_(h−a)(z).

## How many sites can be active?

Let

    A_s = ∏_(i=1)^s (q−1)/(q^i+1),       A_0=1,
    π_a(h) = Pr(central larger-side nullity=h).

For a large integer K, put h0=ceil((K+a)/2), n0=2h0−a and ε=n0−K ∈ {0,1}. Then

    Pr(N≥K)
      = (1+o(1)) π_a(h0) A_h0 A_(h0−a)
                         · [1 + 2ε n0/(q−1)].               (1)

In particular log_q Pr(N≥K)=−K²/2+O_(q,a)(K). The parity factor matters: when the minimal central rank defect allows exactly K active sites, every collapse must be active. When it allows K+1, there can be one silent rank-one collapse, whose position can be any of the n0 visited positive dimensions.

For the proof, no h<h0 is possible because each active step consumes a dimension. At h=h0 all trajectories with N≥K have only rank-one drops: a rank-two drop costs two possible active slots. The all-active probability is the product A_h0 A_(h0−a); replacing any one marked drop by an inactive rank-one drop changes the path probability by 2/(q−1), independently of its state. This gives the displayed main term exactly.

For larger h, on a wing started at s the probability that each dimension in a prescribed set of k dimensions sees an active drop is at most the product of its k marked transition probabilities (skip those dimensions if not reached). The product is at most A_k, attained for the smallest k allowed dimensions. Taking a union over all allocations of K chosen dimension slots across the two wings bounds the conditional tail by

    binomial(2h−a,K) max_(k1+k2=K) A_k1 A_k2.

Here A_s is within q-dependent constants of (q−1)^s q^(−s(s+1)/2). The maximum has k1,k2 as balanced as possible, and relative to A_h0 A_(h0−a) costs at most O_(q,a)(q^(ε h0)). Rectangular rank counts give π_a(h0+δ)/π_a(h0)=O_(q,a)(q^(−δ n0−δ²)). For 1≤δ≤K use binomial(K+ε+2δ,K)≤(4K)^(ε+2δ), and for δ>K use the bound 2^(2h−a). Summing yields o(1) relative to the displayed main term, even when ε=1 supplies the extra q^h0 in the bound. This proves the sharp prefactor without a Gaussian approximation to the rank law.

## How far from center can an active site occur?

On the stationary tile, for H≥a large,

    Pr(any active site at effective depth >H)
        = [2q^a/(q+1)] q^(−2H) + O_(q,a)(q^(−4H)).          (2)

At a designated deep site, condition on the surviving dimension 1. Allowing every possible nonzero diagonal color multiplies the ordinary terminal-mark probability by q−1. Hence the leading probability on either side is (q−1)q^a q^(−2k), using the [all-rank incidence formula](riemann_ferrers_all_rank_palm_quotients_20261210.md), with error O(q^(−4k)). Dimensions≥2 contribute O(q^(−4k)) by counting surviving 2-planes regardless of the current readings. On one wing at most one term of dimension 1 can occur. On opposite wings the [monitored two-seam law](riemann_ferrers_two_seam_interaction_20261210.md), or just the simultaneous planted-line upper bound before imposing terminal readings, gives O(q^(−2k_R−2k_L)) for the intersection; sum over both depths. Finally sum the leading geometric series on both sides and use the one- and two-event bounds. A centered query window therefore discards all active coordinates with the false-negative probability (2), not just an unspecified upper bound. This is a different observable from the [Fourier rectangle influence](shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md), where one resamples upper entries rather than varying prescribed diagonal slots.

Checks: enumerated 6,299,180 ordered pairs of linear forms over F_3,F_5,F_7 for dimensions 1 through 4. The respective counts of zero pair, inactive rank one, active rank one, and rank two agreed with 1, 2(q^s−1), (q−1)(q^s−1), (q^s−1)(q^s−q). The count recurrence is a rank-drop path model with steps of length one or two; compare [Cigler's q-Fibonacci recurrences](https://arxiv.org/abs/math/0407105) for context, not a claimed identification. A further test is whether the higher Grassmannian moments have an analogous sparse *interaction* support: the one-hot law here controls the mean response only.
