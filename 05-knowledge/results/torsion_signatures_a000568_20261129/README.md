# Root-torsion signatures and recursive counts for the tournament metagraph

2026-11-29. Companion to [marked two-torsion and the blue triangle actions](../schoenfeld_level11_torsion_flags_20261129/README.md), [the square-sum torsion criterion](../torsion_thresholds_square_sum_20261129/README.md), and [known burnside enumeration](../../../04-computation/a000568_exact_burnside.py).

## 1. The triangle test, one level deeper

Let E:y²=(x−e₁)(x−e₂)(x−e₃) with distinct roots in an odd finite field. The [full-two-torsion halving criterion](https://archive.mpim-bonn.mpg.de/id/eprint/3001/1/preprint_2016_32.pdf) says (eᵢ,0) is divisible by two exactly when its two nonzero differences eᵢ−eⱼ are squares. Over F_p with p≡3 mod 4, put an arc i→j precisely when eᵢ−eⱼ is square. This is a tournament, and the halving test is exactly the presence of a source. A transitive triple has one source and one Hamilton path; a cyclic triple has no source and three paths. So the root path count tests order four, and gives the identity |E(F_p)[4]|=10−2H for this triple. More generally if s nonzero two-torsion points can be halved then |E(F_p)[4]|=4(1+s), since each nonempty doubling fibre has exactly four elements.

For p≡1 mod 4 the sign rule is **not** a tournament. Put a simple undirected edge between roots with square difference. A halved point is a vertex of degree two. For zero, one, two or three edges the killed-by-four counts are 4,4,8,16. This extension distinguishes the two rank possibilities at level four, not just existence. At higher 2-power levels retain marked points: to get all rational E[2^(j+1)] from E[2^j], keep precisely those parents P with three square differences x(P)−eᵢ (take the identity as always admissible), then take their four halves. This gives a count-and-mark recursion, not a scalar recurrence from the cardinalities alone.

For example let E have roots (0,1,3) over F₁₁ and take its nonsquare twist whose roots are (0,2,6). The twist reverses all root arrows and preserves H=1, but the group sizes are 16 and 8 respectively; only the first has an order-eight point. Indeed over p≡3 mod 4 with full rational two-torsion the smaller 2-primary cyclic factor is exactly C₂ by the Weil pairing, so order eight is equivalent to divisibility of the full group order by 16. If p≡3 mod 8, the two twist orders sum to 2(p+1)≡8 mod 16. Whenever the root tournament is transitive both group orders are multiples of eight; **exactly one** twist then has order eight. For p≡7 mod 8 either both do or neither does. This gives a sharp obstruction to reading the next layer from the unmarked triangle.

There is also an exact density summary for any fixed rational ordered root triple. Put dᵢⱼ=eᵢ−eⱼ and W=span of the rational squareclasses of d₁₂d₂₃ and d₂₃d₃₁. A cyclic reduction at p≡3 mod 4 requires all three cyclically read difference signs to agree, equivalently trivial quadratic signs on W. If [−1] lies in W this is incompatible with p≡3 mod 4. Otherwise the conditional density of cyclic reductions is 2^(−dim W), by quadratic reciprocity and the prime number theorem in arithmetic progressions, or the elementary multiquadratic case of Chebotarev. The rank is one or two: two of the three cyclically read real signs agree and the third differs, so one pair product is negative and is not a rational square. Thus the possible conditional cyclic fractions are 0,1/2,1/4, attained by ordered roots (0,9,25), (0,1,2), (0,1,3).

## 2. Every tournament can arise from one system of elliptic triples

For each n choose distinct odd primes qᵢⱼ>n. At qᵢⱼ arrange xᵢ=0 and xⱼ=qᵢⱼ modulo qᵢⱼ², with all remaining x-values having distinct nonzero residues modulo qᵢⱼ. The Chinese remainder theorem supplies integer x-values satisfying the prescriptions simultaneously, and one may order them by shifts by the whole modulus. Then each xᵢ−xⱼ has odd valuation at its own qᵢⱼ and valuation zero at the primes assigned to all other differences. These difference squareclasses and [−1] are independent: test the separate q-valuations first, then the sign of −1. The multiquadratic Frobenius distribution therefore realizes every labeled tournament on the same n roots equally often among primes p≡3 mod 4, excluding finitely many bad primes. This is realization at varying primes, not a statement that one chosen p has every orientation.

For each three-subset S use the elliptic curve with roots xᵢ, i∈S. Then at any allowed p its failure to have a point of order four is precisely the corresponding hyperedge of C₃(T), the set of cyclic triples. This shows which information the **whole torsion signature** retains:

**It determines the Hamilton count on every induced subset**, and indeed the number of ordered covers by any prescribed list of path lengths there. By [Boussaïri, Ille, Lopez and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), two tournaments with the same labeled C₃ hypergraph differ by a sequence of reversals inside modules (sets with a uniform arrow to/from every outside vertex). Inverting a module gives a bijection on paths: reverse each maximal consecutive run in the module, leaving the exterior entries in place. Each interfacial arc stays valid by uniformity, and the inverse is the same operation. Do this independently on each path of a cover, and restrict first to any subset when needed. Path endpoints need not be preserved; this accounts for why a marked port can carry extra data. The signature does not determine isomorphism type: already at order five there are 9 unlabeled signatures for 12 tournaments. This is considerably stronger than a correlation between triangle and path counts.

## 3. Recurrence over the torsion signature, recovering what the marks lose

Use the module definition of [Boussaïri–Chergui–Ille–Zaidi, Theorem 11](https://cdm.ucalgary.ca/article/view/67935): a realizable C₃ hypergraph and each of its realizing tournaments have the same strong module tree. At each internal tree node its quotient is either empty as a hypergraph (a linear tournament quotient), or a realizable prime hypergraph. At a linear node with d children the realizing quotient can be any of the d! orders; at a prime node it can be exactly the two orientations Q and Q^op on those fixed children, by the C₃ structure theorem. Choices are independent up the tree by homogeneous substitution. In particular a fixed **labeled** signature has exactly
    (product of d! over linear nodes) · 2^(number of prime nodes)
labeled realizing tournaments. The replay checks this on all signatures through order five.

For an **unlabeled** signature H, apply Burnside on Aut(H) to those orientation assignments. For each automorphism, split the internal nodes into its orbits. At one representative of each orbit, the return permutation must fix the assigned orientation. Use d! if a linear node's return fixes all children, else zero; use 2 if the prime node's return preserves the chosen prime orientation, else zero. Multiply these local weights over node-orbits, then average. This gives the number of tournament classes over H. It is a recursive fibre formula, and because ordinary H(T) is constant on each fibre it also gives a refined count by Hamilton height.

There is a scalar generating-function version using the **same prime signature cores** for both sequences. Let A(z)=1+sum a_n z^n be A000568, S(z) the series of nonempty strong tournaments, D(z) the series of nonempty realizable signatures and C(z) the series of connected nonempty signatures. Connectivity of C₃ uses its underlying incidence. Components of C₃ coincide with the strong components of the tournament: a strong tournament's top quotient is prime (or a singleton); the theorem on strong modules and the empty quotient at a disconnection give the equivalence. Thus
    A(z)=1/(1−S(z)),
    1+D(z)=prod_(j≥1) (1−z^j)^[−[z^j]C(z)].
On the first side the components are linearly ordered; on the second they are a multiset.

In the following, R runs over isomorphism classes of realizable prime signatures of order at least 3, G_R=Aut(R), and G_R^+ is the subgroup preserving one choice of prime tournament realization. Put W_g(F)=prod_(cycles of g) F(z^(cycle length)). Then the two prime-root recurrences are
    S(z)=z+sum_R (2/|G_R|) sum_(g∈G_R^+) W_g(A−1),
    C(z)=z+sum_R (1/|G_R|) sum_(g∈G_R) W_g(D).
The first sums over the two quotient orientations as part of the structure; a reversing element fixes neither. The second drops that orientation mark. The factors W_g put a nonempty object on each child, constant on the cycles of g. These are degree-recursive once the prime cores of the requested orders are available. They do not assert that finitely many primes or finitely many state types suffice. Through order five the unlabeled signature totals are 1,1,2,3,9 (nonempty orders 1 through 5), where tournament totals are 1,1,2,4,12.

## 4. An independent cycle-index recurrence, including marked metagraph channels

Here no prime-core inventory is needed. For a multiset of odd permutation cycle lengths λ put
    b(λ)=sum_i (λ_i−1)/2 + sum_(i<j) gcd(λ_i,λ_j),
    z_λ=prod_l l^(m_l) m_l!.
These are the number of free pair orbits and the usual cycle centralizer size. Only odd cycles can fix a tournament: a half-turn of an even cycle reverses an antipodal pair. Odd cycles cannot reverse a pair. The [Davis–Harary Burnside formula](https://oeis.org/A000568) is a_n=sum_(λ odd partition of n) 2^b(λ)/z_λ.

For a recursive generating function retain one marker x_l per odd cycle length, limit parts to ≤l, and call the resulting series F_l(z;x), starting with F_{−1}=1. Adding j cycles of length l yields the update
    F_l(z;x)=sum_(j≥0) [z^(jl) x_l^j/(j! l^j)]
                         · 2^[j(l−1)/2+l j(j−1)/2]
                         · F_(l−2)(z; (x_r 2^[j gcd(r,l)])_(r<l)).
Set all x to one for A. Coefficients stabilize at part size at most the target order. This is the classical Burnside sum arranged as a recurrence with marked substitutions. Specialize all exterior cycles to a weight t: denote the resulting coefficient B_u(t). More generally write B_u(g_l) for per-cycle factor g_l.

Useful related sequences on n vertices, with u the number of unmarked vertices:

| Object up to relabeling | Exact count |
|---|---|
| A rooted vertex (u=n−1) | B_u(2) |
| A marked induced transitive triple (u=n−3) | B_u(8) |
| A marked induced directed triangle (u=n−3) | [B_u(8)+2 B_u(2^gcd(3,l))]/3 |
| Oriented physical arc-edit channels, a source with one distinguished pair (u=n−2) | B_u(4) |
| Channels invariant under exchanging the two sides by a relabeling preserving the marked pair (u=n−2) | B_u(2) |
| Unoriented physical arc-edit channels (u=n−2) | [B_u(4)+B_u(2)]/2 |

For the triple, the identity on three distinguished vertices permits three independent bits per exterior cycle. On a rotating directed triangle, the three vertices supply gcd(3,l) bits against an exterior l-cycle. For channels forget the marked pair orientation, and use the S₂ action on its names: the exchange has a single bit per exterior odd cycle, the identity has two. A reflectable channel is a loop in the class metagraph, **with a relabeling preserving the marked pair**; not every unmarked loop is asserted to have this property. These are physical arc reversals, not tile-complement blue/black lines. At n=5 the last five counts from marked transitive triple onward are 64,24,88,12,50. The replay checks these formulas by independent labeled-orbit enumeration through order five.

## 5. Simultaneously marking arbitrary disjoint cores

There is one generating function for multiple disjoint marked copies of any fixed induced tournament K of order d. Introduce t marking the number of copies, z marking total vertices, and let the linear evaluation L send the monomial representing vertex-cycle multiset λ to 2^b(λ). Use C(g) for the list of lengths of vertex cycles of g in Aut(K). Then apply L coefficientwise to
    exp( sum_(l odd) z^l x_l/l
      + sum_(r odd) (t z^d)^r/(r |Aut(K)|)
           · sum_(g∈Aut(K)) 2^[−b(C(g))] prod_(c∈C(g)) x_(rc) ).
The first term is the outside permutation. The other comes from the wreath product describing permutations of identical marked copies: a block cycle of length r has a uniformly distributed return g, so its vertex cycles have lengths rc. The subtraction of b(C(g)) removes the internal orientations already prescribed. Mixed marked core types are obtained by adding one such term per type, with its own t. For cyclic triangles use G=C₃ and for transitive triples use G=1, which recovers the one-mark formulas above. For exclusively cyclic-triangle packs the strong-component sequence identity A(z,t)=1/(1−S(z,t)) still holds, because a triangle belongs to a single strong component; transitive triple marks may cross components so the same identity does not follow there. For n=6 with exactly two marked directed triangles, the formula gives (512+8·8)/18=32 classes; with two transitive triples it gives 256, and with one of each it gives 176 (one block has a rotational action, the other does not). The replay checks these three by orbiting the 512 cross-orientation matrices directly. This equips the count with actual finite marks on which groups act, not inferred latent labels from the fifteen rational torsion types.

Run python3 replay.py for the halving and twist controls, the marked Burnside counts, and the exact labelled signature fibres.
