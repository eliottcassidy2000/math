# Every tournament offers both attachment residues, each with probability at least one quarter

December 10, 2026. [Gauss's transitive-backbone mod-4 law](https://github.com/eliottcassidy2000/math/commit/7ff8de187fecefb9817dbb632716e07335b8be81) computes a fine period. The same positive cut and odd-cycle formula give a uniform statement for **every tournament** with at least two vertices: at least one quarter of attachments preserve H modulo 4 and at least one quarter flip it. Both constants are sharp. The joint law of complementary attachments adds a simple obstruction for realizing both binary children with complementary words.

Let D be the [even-path attachment weight](harmonic_chan_pak_even_path_attachment_cut_20261210.md), so H(T+z)=H(T)+2q(z) where q is its directed cut, now reduced modulo 2. The polar form B of q is the symmetric zero-diagonal matrix with entries D_ij+D_ji modulo 2. The sum of its upper-triangle entries is **odd**. Indeed the total directed weight is F_T(2)/2−H(T), by the mean identity. The [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569) gives F_T(2) divisible by four for n≥2. Each packing term with at least two quotient atoms contributes a multiple of four; a one-atom term requires a spanning odd cycle, which already comes with a factor two and is then evaluated at 2. Since H(T) is odd, the total D weight is odd. Therefore B is nonzero, and its alternating rank over F₂ is at least two.

For a uniformly random bit vector, put μ=E(−1)^q. Squaring the expectation and differencing the two arguments shows
    μ² = 2^(−n) sum_(v in rad B) (−1)^q(v).
On the radical q is linear, so μ is zero or has magnitude 2^(−rank(B)/2), at most 1/2. The two residue probabilities (1±μ)/2 are each at least 1/4. The transitive two-vertex board attains preservation probability 3/4 (just one directed arc of D). The directed triangle attains flipping probability 3/4 (each of the six nontrivial cuts has exactly one outgoing triangle edge, and even paths have just two vertices).

## Complementary words see only one additional parity bit

Write δ_i=sum_j(D_ij+D_ji) modulo 2, the undirected degree parity. For a bit vector x and its complement,
    q(x)+q(1−x) = sum_i δ_i x_i   in F₂,
because the left side counts the undirected crossing weight. Thus jointly
    Pr(q(x)=a,q(1−x)=b)
      = [1+μ(−1)^a+μ(−1)^b+1_(δ=0)(−1)^(a+b)]/4.
If δ is nonzero, each ordered different-residue pair occurs with probability 1/4. If δ=0, all complementary attachments have the same residue. In that case a pair of targets 2H−1 and 2H+1 cannot be realized by complementary attachments, as those two counts differ modulo four. In particular this obstruction holds for a vertex-transitive tournament: the directed D weights are automorphism-invariant, so incoming and outgoing totals are each constant across vertices and are equal, giving δ=0.

This universal residue fact does not make a specified attachment count attainable: it separates an exactly controlled parity loss from the unresolved integer cut spectrum.
