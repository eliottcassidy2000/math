# Three independent boundary tests at 21 and 63

## 1. A precise permutation-versus-arithmetic model

A two-label swap requires no arithmetic. To realize it as the golden conjugation of two scalar roots, however, require sum 1 and product −1, i.e. x²−x−1=0 or (2x−1)²=5. By quadratic reciprocity, for odd p≠5 the discriminant splits iff p≡±1 mod 5. Both p=3 and p=7 are inert; the nonzero square lists are {1} and {1,2,4}. Yet the Jacobi symbol (5/21)=(−1)(−1)=+1. Thus a combined sign reports a false positive; neither scalar component has a root. This makes one exact model of the distinction in the prompt, not an identification of every permutation model at 21 with golden conjugation. Compare the [earlier reciprocity switch square](../chanpak_reciprocity_pentagon_gate_20261205/README.md) and [golden coefficient reader](../golden_prime_clocks_20261003.md).

The signed roots have arithmetic mean 1/2 and product −1. Their magnitudes have geometric mean 1 and arithmetic mean sqrt(5)/2, so extracting the latter as a scalar requires exactly the same lost square root, not a different condition. Keeping both coefficients instead makes the model work arithmetically: in R=(Z/21)[phi]/(phi²−phi−1), conjugation sends phi to 1−phi and the Fibonacci shift is multiplication by phi with determinant −1. CRT identifies R with F9×F49; the smallest unital finite scalar extension of Z/21 containing a root has 441 elements because each component must contain the indicated field. The shift has orders 8 and 16 on the two factors and hence 16 on the whole ring. For example phi^8=13+21phi, which is 1 modulo 3 but −1 modulo 7. This is a literal hidden coordinate, not a scalar rescue at 63: the scalar root still fails modulo 63.

The arithmetic failure cannot be the cause of the tournament holes. The [physical all-moduli theorem](../one_apex_all_residues_20261116/README.md) produces one-apex tournaments in the residue classes of **both** forbidden counts for any modulus, even at every sufficiently large order. Any obstruction distinguishing 7 or 21 from every actual count needs more than a finite congruence sieve on H.

## 2. Means on the sevenfold ray

The geometric and arithmetic means of 7 and 63 are 21 and 35. More generally for x=7·3^j, the pair (x,9x) has means G=3x, A=5x; A²−G²=(4x)². This is a homogeneous counterpart of the [older AM–GM square gap](../prime_string_ferrers_amgm_reciprocity_boundary_20261205/README.md), where the half-gap was fixed. Here the multiplicative middle fails before the additive middle does. A 35-path witness has outgoing masks (34,116,1,39,109,4,45) in zero-based order (direct subset DP). The 63-path one-apex witness below and a triangle of count 3 produce all upper endpoints and all AM heights by ordered joins. The GM height fails just at j=0; the lower endpoint fails just at j=0,1 by the known exclusions. Also every witness of count 63 has only one nontrivial strong component: a nontrivial count factorization would use 7 or 21, forbidden by [THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). Hence 63 is a genuine new component, not a glued realization of 21.

## 3. A full spoke classification for the old Mersenne fan

Use the [old strong one-apex fan](../one_apex_all_residues_20261116/README.md): spine 1,..,L, apex 0, losing marks A={a,b,L}, a=floor(k/2), b=k+1−a, L=k+1=a+b, k≥4. Its count is 2^k−1. The [earlier 61/63 flip](../chanpak_63_group_actions_20261129/PAIRS.md) came from a square and two contacts. Here we explain why that same height pair is singled out by the balanced fan's entire family of apex spokes.

All odd cycles use the apex, so the known count formula is 1 plus the sum of 2^(t−1) over marked t≥2, minus 2^max(t−s−1,1) over each ordered pair s<t of marks. It is valid even if a flip puts a mark at 1: no cycle can end at position 1 and it still forbids first contact at 1. Reversing an apex spoke toggles one mark. Adding t changes H by its singleton contribution minus its pair contributions.

* Adding 1 strictly decreases H by at least 6. If 2≤t<a, the contribution from the pair with L alone exceeds the singleton by more than 2, since L−2t≥3.
* The only possible a<t<b is t=a+1 in the odd case b=a+2. The L-pair equals the singleton and the two other pairs cost 2 each.
* For b<t<L each of the three pair contributions is at most 2^(t−3), since a,b≥2, L=a+b, and t≥4. Thus the increase is at least 2^(t−3). Only t=4 can contribute +2; this forces k=4, and direct substitution gives +2.
* Deleting a increases H by 2^(b−1)−2^(a−1)+2^max(b−a−1,1)≥4. Deleting L decreases it by 2^k−2^(a−1)−2^(b−1)>2.
* Deleting b decreases H by 2^(b−1)−2^(a−1)−2^max(b−a−1,1). For k even this is 2^(a−1)−2, equal to 2 only at a=3, k=6. For k odd it is 3·2^(a−1)−2≥4.

Therefore among **all apex spokes in all these balanced fans**, the only absolute gain-two crossings are 15→17 and 63→61. The latter is the literal flip of 0–4 on the eight-vertex fan {3,4,7}→{3,7}. This does not classify flips away from the apex or in other families.

## 4. What the smooth dimensions do and do not share

The known smooth-Poincaré positive dimensions below 140 are 1,2,3,5,6,12,56,61, with dimension 4 unresolved; the odd list is complete. [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) and [Behrens–Hill–Hopkins–Mahowald](https://arxiv.org/abs/1708.06854). There is a genuine dyadic landmark at this end: in the odd-dimensional topology at 61 the adjacent Kervaire dimension is 62=2^6−2, and the vanishing of the 61-stem is an additional theorem, not a consequence of 62 alone. In the fan, the same three integers are 61 and 63 as counts, and 62 as their midpoint; the low change is physically one spoke. This is a correspondence of exact boundary locations, not of invariants.

The other endpoint difference 63−56=7 has a different exact explanation: 56=7·2³ and 63=7·3². In fact these are the only adjacent pair on the two seven-scaled power rays with binary exponent at least 3. The equation 2^a=3^b+1 is impossible modulo 8. For 3^b=2^a+1, reduction modulo 8 forces b even; the consecutive integers (3^(b/2)±1)/2 have power-of-two product and must be 1 and 2. This gives (a,b)=(3,2), exactly the same 9−8 that allows the 5↔7 minus-Collatz cycle. This explains the spacing of 56 and 63, not why 56 is smooth or why an even number such as 56 should be in an odd spectrum.

The useful principle is to specify the allowed operation before treating an integer as a boundary. The scalar CRT boundary, exact strong-component factorization boundary, local physical spoke boundary, and stable-homotopy boundary are separately meaningful; none transfers by matching labels alone.

Replay: node replay.js verifies the marked counts by subset DP through k=9, checks all spokes through k=200, and checks the golden scalar and shift calculations. The spoke theorem itself is all-order.
