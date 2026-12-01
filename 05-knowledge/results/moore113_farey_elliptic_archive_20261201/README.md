# 15–112–113 across the archives: two exact transfers and a prime cutoff

The full triple appears in at least four earlier lines of the indexed math repository. The most useful discovery is that it also appears **unwritten** in the old elliptic square-sum table as the square roots **97, 113, 127**. On the Moore side the old 112-contact count is not just the same digit string: a transposition of any two vertices recovers the original Farey fractions 7/15 and 8/15 as its actual squared spectral masses. No degree-57 existence claim follows.

## 1. Four older occurrences of the full triple

| Earlier session | What 15–112–113 was doing |
|---|---|
| [September Pythagorean semicircle](../collatz_mod6_20260917_pythagorean_semicircle.md) | First of the four primitive triples with c+b=225: (15,112,113), (105,88,137), (165,52,173), (195,28,197). |
| [October Farey masses and conductance](../native_guard_moves_farey_20261023/farey/FAREY_MASSES_AND_NATIVE_CONDUCTANCE.md) | Odds of the consecutive masses 7/15 and 8/15 give Euclid parameters 8,7; the smaller mass is the sixth step from 1/3 on that Berggren ray. |
| [October twin-prime Berggren fibres](../twin_pythagorean_124_20261026/tree/RESULT.md) | Exactly two primitive triples have odd leg 15: split 15 as 1·15 or 3·5, yielding (15,112,113) or (15,8,17). |
| [November residue-290 machine comparison](../residue_290_transport_20261102/machines/RESULT.md) | Same two triples as a control: the second has a nonunit prime factor split and the first does not. Forgetting this guard identifies the wrong nodes. |
| [Current centered Moore triangle](../moore_zero_set_centered_pythagorean_20261201/README.md) | For degree 57 it comes from the centered Seidel gap 15 and the consecutive pair 2(d−1), 2d−1. |

The spectral filter divides 15, and its roots for Petersen, Hoffman–Singleton and the missing graph are respectively 3,5,15. The twin split 3×5 is literally the product of the two earlier spectral roots, and the companion (15,8,17) lies in Hoffman–Singleton's old c+b=25 fibre, next to (5,12,13). In the 225 fibre the retained leg difference c−b=1 selects the first row member, rather than the other three. This is an arithmetic relation between the three graph labels, not an operation that constructs the third graph.

## 2. The contact trade recovers the Farey pair

For any diameter-two Moore graph of degree d, let a=A_uv be 1 if the two chosen vertices u,v are adjacent, else 0. Then their common-neighbor count is 1−a. Swapping the labels u,v loses exactly **2(d−1)** old edges and adds the same number: only the outside neighbors that belong to exactly one of the two vertices contribute. This holds for adjacent as well as nonadjacent pairs and without freezing a root. At degree 57 it recovers the [sharp 112-contact rooted transposition](../moore_rooted_trade_fibonacci_20261130/README.md).

The unsigned support of the change is exactly K_(2,112): the two exchanged vertices and the 112 outside sites form its two parts. Thus its cycle rank is **111**, it loses **112** edges, its centered active coordinate space has dimension **113**, and it touches **114** sites. Distinguish the centered ambient dimension 113 from the rank **two** of the actual edit. This support is planar, regardless of the full graph.

To see why the two old Farey fractions appear, write δ=e_u−e_v and z=Aδ+aδ. These vectors are orthogonal, with squared norms 2 and 2(d−1). The swapped matrix is A'=QAQ for Q=I−δδᵀ; the difference is exactly −δzᵀ−zδᵀ. Its two nonzero eigenvalues are ±2√(d−1). On span(δ,z), A has eigenvalues (−1±t)/2 with t=√(4d−3); the projection onto the larger centered eigenspace is the restriction of (A+(t+1)I/2)/t to the mean-zero subspace. Thus the squared proportions of δ in the two eigenspaces are, for t=2m+1,
$$
\frac{m+1-a}{2m+1},\qquad \frac{m+a}{2m+1}.
$$
Swapping from an adjacent to a nonadjacent pair interchanges the two proportions. At degree 57 they are precisely **7/15 and 8/15**, not a probabilistic model imposed from outside. The original and exchanged positive eigendirections in this plane have principal angle θ with
$$
\cos \theta=1/t,\qquad \sin^2\theta=4(d-1)/t^2 .
$$
Indeed the exchange is a reflection in the δ,z basis, and the difference of the two spectral projections on this plane has operator norm 2√(d−1)/t. The exact relation **225−224=1** is therefore the same lost-contact budget after spectral normalization. The result does not give a non-relabeling trade or assert that a Moore adjacency at 57 exists. The verifier checks every swap in the two known nontrivial degrees.

## 3. The elliptic square-sum chart had the whole triple already

The old [Keller/congruent-number carrier](../cullen_woodall_rank_three_20261130/CARRIER.md) has anchors (3,3363,6723), and the leaf 9406 gives square roots **97,113,127**. Read this backwards:
$$
97=112-15,\qquad 127=112+15,\qquad
113^2-97^2=127^2-113^2=3360.
$$
In the three-squares-to-right-triangle map, the legs are (127−97,127+97) and the hypotenuse 2·113. That is exactly **twice (15,112,113)**, with area 3360; at primitive scale the area is **840**. So 113's role in the old induced K₃,₃ and its 23↔25 tournament gadget is transported by an explicit algebraic map. It was not merely a prime in the table.

In the ordinary square-sum graph on 1,…,113, vertex 113 has five backward neighbors **8,31,56,83,112**, with square roots **11,12,13,14,15**. The final edge 112–113 is the unique consecutive-label edge with square root 15. More generally the consecutive-label birth for an odd root t is ((t²−1)/2,(t²+1)/2), so the large leg and hypotenuse in the Moore triangle really are neighboring labels. Retaining only prime labels leaves contacts to 31 and 83. Their old distance is six, so 113 adds an eight-cycle. This extends the [first-25-prime Γ=99 graph](../gamma99_first25_prime_detours_20261201/README.md), whose active component already contains both 31 and 83. There 97 is the 25th prime and equals Γ−2; in the elliptic chart its value follows instead from 112−15.

## 4. A dyadic Gaussian clock and a prime headcount

The Euclid parameters are 8,7, with 8 a power of two. Thus 113=8²+7² is prime, and 15²≡−1 mod 113. More specifically 2⁷≡15 and 2¹⁴≡−1, with ord₁₁₃(2)=28 (the only other possible order would be 4, since 7 is prime). The same identity comes from the Sophie Germain factorization
$$
1+4s^4=(2s^2-2s+1)(2s^2+2s+1),\quad s=8,
$$
giving 2¹⁴+1=113·145=113·5·29. For arbitrary s=2ᵏ, the smaller factor is the hypotenuse of the consecutive Euclid triple using (s,s−1), and the centered candidate root is 2s−1. Combining with the Moore divisibility filter 2s−1 | 15, and restricting to k≥1, leaves s=2 or 8. Thus only Petersen and the missing candidate sit on this **dyadic Euclid subfamily**; Hoffman–Singleton uses (3,2), off this subfamily. For 113, its multiplicative group has 112 elements and its sign quotient has 56 slots. Quarter-turn multiplication by 15 descends to a fixed-point-free involution on those 56 slots. It does not give an allowable full branch transport: the repo's [primitive holonomy theorem](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md) already excludes using a common cyclic or dihedral action on the slots.

There is also a finite cutoff coincidence: 113 is prime number 30. It is the first cutoff where the list has **15 Ogg primes and 15 other primes**; through 112 it is 15+14. The Ogg-induced square-sum graph still has 14 internal edges; at this cutoff there are also 11 edges across the two lists and 5 within the 15 non-Ogg primes. This is an exact census, **not** a derivation of the Moore spectral gap from moonshine. See the [earlier typed fifteen ledger](../analogy_reduction_atlas_20261025/LEDGER_15_25_MULTIPERFECT.md).

## 5. What the three numbers mean for tournaments and Collatz

On seven vertices exactly **four** unlabelled tournaments have 113 Hamiltonian paths, and all are rigid. A fixed Hamilton frame leaves 15 orientation bits, so all 32,768 frames can be checked. There are 452 presentations with count 113. The automorphism group acts freely on Hamilton paths, and its order divides both 113 and 7!, hence is one. Thus the isomorphism count is 452/113=4. Order six has maximum 45, so seven is smallest. Every order-seven witness has exactly **one** arc reversal to 111 and **none** to 115. For example lexicographic backward masks 8484 and 8500 flip the pair (0,5), giving 113 and 111. Thus 112 occurs as a physical midpoint, not as an odd path count. The one-apex/transitive-deletion formula from [the old residue paper](../one_apex_all_residues_20261116/README.md) does not realize 113: after trimming initial zeros and terminal ones, spine length n≥3 costs at least 1+2^(n−2), so n≤8 and the finite screen is exhaustive. The older [graft audit](../session242_congruent_descent_20261110/graft_audit/REPORT.md) instead encodes 113 as the cofactor in a strong 791=7·113 construction, even though 7 is not separately realizable. These are all different uses of 113.

Ordinary Collatz gives τ(27)=111 and consequently τ(54)=112, τ(108)=113 and τ(216)=114. The first three are also the least inputs that attain those exact times (bounded verification). The [prior inverse generating function note](../collatz_total_record_generating_functions_20261129/README.md) calls out 54:112 and the intervening jump to the record 73:115. The number 113 as a *starting input* instead takes 12 steps. The 111–114 ladder has the same integers as the transposition support but no map from Collatz time layers to those sites is established.

## 6. Further archived occurrences, with their scope

| Number | Where and what it measures |
|---|---|
| 15 | The [Mazur contact chart](../moore_mazur_contacts_20261129/TORSION.md) actually labels the edges of K₆ by 15 torsion types; deleting a star gives ten duads whose disjointness graph is Petersen, under the stated incidence assignment. The 15 Ogg primes are a different input list, not an automatic matching. |
| 15 and 56 | The [finite-geometry atlas](../free_bits_seven_fiftysix_20261028/ATLAS.md) has 15 points of PG(3,2) and 56 spreads; the 56 E₇ weights, 56 order-six tournament types and 56 Moore leaves are distinct objects. Doubling a sheet count is not a theorem identifying them. |
| 15 | The [square-sum/flow archive](../pollock_pell_square_letters_20261128/README.md) uses Q₁₅ for a root-3,4,5 path. The [Petersen flow route](../petersen_kuratowski_flow_triangles_20261128/README.md) finds exact 3–4–5 energy at the K₃,₃ exit but not the K₅ exit. Those are flow-energy statements rather than spectral projection masses. |
| 112 | The [Farey phase sieve](../chanpak_odd_square_spines_20261122/SQUARE-PRIMES.md) has exponent period 112. It is not the order of 2 mod 113, which is 28. |
| 112 | The [chessboard weave](../chessboard_weave_20261006.md) has 112 grid edges, 64 in rings and 48 between them. Its LRC denominator 112 in a separate finite chart does not follow from that edge count. |
| 112 | The [prime-290 carrier](../session146_carrier_primegame_20261103/prime290/normal.out) has a finite 112-site, 81-edge graph and a separate 112-entry residue row; neither furnishes a Moore transposition. The [return budget](../changing_core_returns_20261113/returns/BIRTH_BUDGET.md) also contains an actual marked cover count 112 on one H=71 core, not a full tournament count. |
| 1120 | The [order-11 Moore notes](../moore_fixed_order_spectra_20261124/ORDER11-ORBIT-PACKETS.md) explicitly distinguish their compression data from the old order-five 1,120 null flips. It is not ten independent copies of the 112-contact trade. |

Archive method: searched the indexed shared math repository for the compact, spaced and Unicode triple, then filtered individual number searches using mathematical terms and inspected source passages. The catalogue covers the dated sessions linked above, not deleted revisions, inaccessible private repos, or every bare numeric hit. The links with the strongest exact transfers are the elliptic three-square carrier and the Farey pair recovered from a Moore transposition.

Run `python3 verify.py` for the finite checks and literal tournament witnesses.

## Two further exact checks

The October unit-circle archive leads to a **different** Petersen at 113: the Gaussian square of 8+7i splits the standard norm, giving a 112-direction triangle-free host with an induced Petersen that lifts to every 113-adic level. [Ten points, determinant, and lifts](SPLIT-CIRCLE.md). Separately, the route-energy argument now proves a stronger gap: for a triangle-free degree-57 candidate, nonzero means at least **62 squares**. [Square incidence and wedge certificate](SQUARE-GAP.md).
