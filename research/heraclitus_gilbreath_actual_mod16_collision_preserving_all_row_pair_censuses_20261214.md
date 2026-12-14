# A real-prime mod-16 collision even after preserving every row's ordered sign census

**Status: FINITE-EXACT.** [Kaczynski's mod-16 joint ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) showed a gap in the individually visible sign reads. Combine it with the [exact pair-census move calculus](https://github.com/eliottcassidy2000/math/blob/325be8ca148381c781c749c1df35dab3e955508e/research/heraclitus_gilbreath_pair_census_run_transport_and_exact_wall_repair_20261214.md): all five ordered pair censuses, with both endpoints pinned in every row, **still** do not determine the next bit. There is only one adjacent, census-neutral exchange between the two complete sign tapes.

Here are consecutive-prime packets and their *full* gap differences:
~~~text
1281883 1281899 1281937 1281941 1281961 1281971 1281979
5186963 5187011 5187089 5187109 5187113 5187131 5187139

16 38  4 20 10 8
48 78 20  4 18 8
~~~
Prime labels agree entrywise modulo 8. Encode a negative signed difference as 1, reading rows from the original gaps to the apex:
~~~text
01011   01101
0111    0111
010     010
01      01
0       0
~~~
All comparisons are strict. In the first row the two exchanged bits have both external neighbors equal to 1. Its ordered pairs 00,01,10,11 have counts (0,2,1,1) in both packets, with endpoints 0,1. Every other row agrees even pointwise. With the entire even source and the ordinary backward flat parity gauge w_i=(-1)^(5-i) gap_i/2, the flat read is 4 modulo 16 in both. The individually visible record in apex-first (a,j) order is 0010x0x11x0xxx1 in both (x means L=0 mod 4). The actual full-gap apices are **4 and 12**.

## The missing bit, without fitting an extra parameter

In the convention of the linked joint ledger, only the two gates (a,j)=(4,2),(4,3) change. Both have L=0 mod 4 and they have no mutual quadratic edge because they share a layer. For (4,2) every Q to earlier gates vanishes. For (4,3) the four nonzero Q neighbors are (1,0),(1,1),(3,2),(3,3); their actual bits are respectively 0,1,1,1. After freezing the other rows, its correction coefficient is therefore 2 mod 4 after division by 4. The pair-census-neutral swap toggles that one surviving term and shifts the answer by 8 modulo 16. This is an interaction with **fixed** other rows, not a direct quadratic edge between the exchanged sites.

## Replay

Trial-divide every integer in each closed packet interval and retain the primes. Then iterate y'ᵢ=|yᵢ₊₁−yᵢ|, recording the sign bit of each signed difference, and evaluate the following finite formulas (out-of-range binomials zero):
~~~text
flat = 2 sum_i C(5,i) w_i
L_(a,j) = C(a,j) sum_i C(5-a,i-j) w_i
Q_((a,j),(4,k)) = C(a,j) C(4-a,k-j) sum_i C(1,i-k) w_i  (a<4).
~~~
Direct trial division and both difference tapes were checked. The witness was found by scanning tie-free seven-prime packets below six million with key (prime label residues, flat mod 16, the visible record, and each row's endpoints, weight and transitions). The witness does not require the search to be exhaustive or minimal. It is a depth-five interior cone, not a dyadic or prime-2 red-wall result. It rules out rescuing this particular observer by adding all row-wise adjacent-pair histograms, even with marked endpoints; it does not rule out a situated read or establish any lower bound on the integer wall.

## Individual certificates versus symbolic XORs on the same two boards

The full common high-bit polar matrix (including its low-bit carry clique) has rank 8. The nonzero low form kills its radical, so the [joint parity theorem](https://github.com/eliottcassidy2000/math/blob/117db1dae693b023f21c62e9903ca1a8ebabe379/research/heraclitus_gilbreath_mod16_exact_joint_low_high_parity_query_cost_20261214.md) gives five XOR reads on either board. In contrast their exact individual-sign certificate sizes are **11 and 12**. The first board's forced solo-flip list is
~~~text
(0,0) (1,0) (1,1) (2,0) (2,2) (3,0) (3,1) (3,2) (4,0) (4,3) (4,4)
~~~
and the second adds (3,3). Substituting the supplied gate bits in the above L,Q formulas gives these forced sets by the nonzero solo derivative criterion. Each set already covers every interaction edge, so it suffices by the [all-layer certificate test](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md); there is no matching surcharge here. All 2^15 possibilities were searched as candidate certificate masks, and all 2^15 vectors tested against the polar matrix. The two boards have the same polynomial since their source residues agree, yet they have different individual certificate costs even after both observer outputs are coarsened by the same row-by-row pair census.
