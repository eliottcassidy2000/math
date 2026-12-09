# Collatz stopping: a tensor-resolution obstruction and an integer-height budget

This extends the [phase-conditioned stopping proof](collatz_stopping_phase_subtree_20261209.md), [the affine descent horizon](session307_symmetry_and_collatz_20261113/DESCENT_HORIZON.md), and the separation of marked and unmarked data in [the circuit moment note](relational_circuit_reciprocity_6_12_24_20261209.md). The two new scoped results are a lower bound for a precise tensor observer and a length-uniform error bound for a height-sensitive carry approximation. Neither gives universal stopping.

## 1. Even ordered tensor moments can hide a first drop

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x. Encode a time word w in {0,1} by its noncommutative polynomial

    Q(w)=∏_(i in time order) (1+X_(w_i)).

The tensors through degree d record all ordered observations at d or fewer distinct times, summed over those times. Equivalently they count scattered subwords of length ≤d. This is the [binomial-equivalence observer for words](https://arxiv.org/abs/1812.07330), not a claim about every possible tensor encoding, in particular not one that retains exact time labels or actual heights.

Take U_0=1011, V_0=1110 and recurse

    U_(j+1)=U_j V_j,     V_(j+1)=V_j U_j.

Their Q-polynomials match through degree j+1. At j=0 they have the same letter counts. If products A and B have difference in degree ≥d+1, then

    AB−BA = (A−B)(B−1) − (B−1)(A−B)

has difference in degree ≥d+2. This is the useful commutator calculation behind the construction.

Nevertheless all positive lawful seeds n>1 in U_j drop at step 2, since its first two letters 10 give (3n+1)/4<n. No positive lawful seed in V_j drops through its entire word. In fact V_j begins with V_0, whose every prefix coefficient is ≥1. Every entire U_0 or V_0 has coefficient λ=27/16, and the smallest internal coefficient of either is 3/4. Thus after the first base block even the smallest later prefix coefficient is at least λ·3/4>1; affine carries are nonnegative. By the parity-vector bijection each word of length L=4·2^j has exactly one source in every dyadic height block [h·2^L,(h+1)·2^L). Take such a block above 1. Same horizon, same height block, both odd seeds, all these tensors equal, opposite stopping answers. Therefore a universal exact first-drop predictor that only uses this observer and the common height bin requires degree at least j+2=log_2 L on the displayed horizons. This is a lower bound on the observer, not on algorithms that have the exact seed.

One can even fix arbitrarily many common initial data bits. For a common prefix 1^r, choose m with 2^m>(3/2)^r. Use U_0=0^m 1^ell and V_0=1^ell 0^m behind the prefix, choosing ell so the common block coefficient is at least 2^m. The same tensor argument applies; prepending the common prefix does not break equality. In the first class the prefix ending in the m zeros has coefficient below one, so for all sufficiently large seeds in that cylinder the exact affine orbit drops. In the second class all coefficients remain at least one: the first V_0 starts with ones and leaves enough banked coefficient to absorb even a full run of m zeros in later blocks. The common 1^r records the same r low seed bits (the class −1 modulo 2^r). Any prescribed finite terminal precision can also be made shared while keeping the stopping contrast: append a shared run of ones long enough to protect V against a chosen shared final parity word, and compare the two states just before that final word: the shared final word of length s forces them to agree modulo 2^s. The affine and residue translations are genuine; equality of moment tensors alone cannot detect the first-difference location.

## 2. A lossless compositional alternative is a lower envelope, not fixed moments

For each word w store its exact affine endpoint F_w and the envelope

    E_w(x)=min_(1≤j≤|w|) F_(prefix j)(x).

For concatenation, with v applied after u,

    F_uv = F_v ∘ F_u,
    E_uv(x)=min(E_u(x), E_v(F_u(x))).

Thus exact stopping at a lawful positive seed means E_w(n)<n. This is a compositional min/affine state, keeping the original comparison level even after insertion. Simply retaining a Boolean “v drops below its own input” is insufficient. One economical simplification is to discard any prefix whose endpoint slope is at least the slope of an earlier nonempty prefix: if F_j(x)=A_j x+B_j, then B_j/A_j is nondecreasing since each additive contribution enters with positive sign. Such a later line is dominated on x>0. Only strict successive record-low slopes can contribute to the envelope. This does not give a uniform finite number of hull pieces.

As an elementary audit link to the [one-head exception theorem](../../01-canon/theorems/THM-4512-coefficient-descent-classes-one-member.md), each contracting prefix imposes a ray condition x>B_j/(1−A_j); the address controls which integral lifts lie in that ray. The new fact in Section 1 is precisely which order of *moment information* can fail to locate those inequalities, even with shared height and low bits.

## 3. Go beyond the observer: price the additive terms by distinct occupied height slots

For the odd accelerated map write n_0=n, a_i=v2(3n_i+1) and n_(i+1)=(3n_i+1)/2^a_i. Exactly

    log(n_k/n) = k log 3 − (sum_(i<k) a_i)log 2 + C_k,
    C_k = sum_(i<k) log(1+1/(3 n_i)).

Assume the first k inputs are distinct and all ≥n (otherwise a repeat has closed a cycle, or descent has already occurred). Then for degree d≥1 let M_l=sum_(i<k) n_i^(−l). The alternating log series gives

    | C_k − sum_(l=1)^d [ (−1)^(l+1) M_l/(l 3^l) ] |
       ≤ M_(d+1) / [(d+1)3^(d+1)]
       ≤ [ n^(−d−1)+n^(−d)/(2d) ] / [(d+1)3^(d+1)].

The last bound places the distinct odd inputs in the cheapest possible height slots n,n+2,n+4,..., then bounds the remaining sum by an integral. In particular the first reciprocal moment gives an additive error ≤1/(18n²)+1/(36n), **uniform in elapsed time** even for arbitrarily long nonrepeating survivors. At any fixed approximation degree the error tends to zero with the starting height. The first moment itself is not uniformly small under this argument: it can grow logarithmically in k.

A deterministic upper certificate at the first-order level is already better than treating every input as if it stayed at height n:

    C_k ≤ (1/3)[ 1/n + (1/2)log(1+2(k−1)/n) ].

If the observed coefficient gap G=(sum a_i)log 2−k log 3 is greater than this bound and the inputs have not repeated, then n_k<n. This is a certificate, not a claim that G eventually attains the required margin. For k much smaller than n the natural bound is still of size k/n.

### Charge the height slots to the actual suffix labels

The previous [phase](collatz_stopping_phase_subtree_20261209.md) only records n_i modulo 3. A length-m valuation suffix fixes its residue modulo 3^m exactly, since expanding the affine word backwards from the terminal side yields

    n_i ≡ sum_(j=1)^m 3^(j−1) 2^(−a_(i−1)−...−a_(i−j))  (mod 3^m),   i≥m.

The powers of 2 are invertible there. If a residue class has c_r actual visits, put its smallest possible odd height ≥n at h_r. Its reciprocal budget is at most sum_(j=0)^(c_r−1) 1/(h_r+2·3^m j). Sum over the residue classes and keep the first m inputs separately. The same bound works for reciprocal powers, or directly for the monotone charge log(1+1/(3x)). This is the maximum over relaxed sets with those occupancies; it doesn't assume any random mix on a single orbit. With m=1 the post-initial labels are two rails, 1 and 5 modulo 6. Sparse occupancy can strictly improve the unsorted estimate. A practical target is to prove an arithmetic sparsity or height inequality on these *visited* suffix rails, not merely compute their law across random starting residues.

The unsolved step is to force a gap that pays the first reciprocal moment or to eliminate the survivor entirely by another integer obstruction. The tensor result says why bounded-degree parity information cannot substitute for it. These claims leave [Tao's almost-all theorem](https://arxiv.org/abs/1909.03562) and the universal conjecture distinct.
