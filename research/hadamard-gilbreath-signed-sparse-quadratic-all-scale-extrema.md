# Signed quadratic sparse supports: exact all-scale sign-schedule extrema and two seam switches

2026-12-22. Extends the [unsigned all-weight transfer](https://github.com/eliottcassidy2000/math/blob/f4533e4857cdb5064614d25c9d1d9101788bb97d/research/hadamard-gilbreath-or-quadratic-all-sparse-pulse-transfer.md) and Parmenides's sign-sensitive prime-residue pair-state automaton. It independently reproduces his constant and alternating 128-slot counts, then varies every possible marked sign assignment. The signed residue language uses negated signed second half-gap differences modulo3 (global sign convention immaterial), whose nonzero value is the majority residue of the three odd primes (>3), with zero if all agree. Each nonzero mask site requires its specified sign. These are synthetic comparison schedules until actual signs are certified.

## All-weight reduction; exactly two ordinary seam types

Let n=2^k, k≥4, and m=k−4. In the quadratic pins (addresses missing at most two bits), independent blocks are:
* one terminal compound block of 11 pins, relative physical positions 0,2,3,4,6,7,8,9,10,11,12 (runs 1,3,7);
* m ordinary 4-pin blocks with positions 0,2,3,4;
* remaining isolated singleton pins (always feasible for either sign of a nonzero residue).

Two unpinned positions between blocks reset the prime-residue pair state completely: given any incoming pair, two arbitrary subsequent residues can create any outgoing pair. A single unpinned site does not reset this state. Inside each block use the four pair states, start with all four, append either residue, emit 0 on an all-equal triple and ± according to majority otherwise. A nonempty output-state subset is exact existence, without counting multiple lifts.

For t ordered pulse rows, write a,b,c for their low three zero-bit columns as before. Given any high zero-bit column w, encode its four-pin mask by q=(<ones,w>,<a,w>,<b,w>,<c,w>) with first component lowest bit (ordinary physical order is c,b,a,ones). Exact four-state enumeration on this 5-slot block gives:
* When the signs on the outer pins of its three-run AGREE, the only excluded signatures are 2,10, i.e. (q_b,q_a,q_1)=010.
* When those two signs DISAGREE, additionally exclude 5,13, i.e. (q_b,q_a,q_1)=101.
Other sign choices on that block do not change its accepted mask set. This is a finite 16-mask ×16-sign verification of the literal automaton, not a sign independence assumption.

Define I as the binary span of columns (1,a_i,b_i,c_i) in F2^4, r=dim I. Every q∈I occurs uniformly 2^(t−r) times among w. Let λ0,λ1 be that multiplicity times the count of accepted q in I in each of the two ordinary block types. Their joint ratios to 2^t belong exactly to
    (1,1), (3/4,3/4), (1,1/2), (1,3/4), (7/8,3/4), (3/4,1/2).
These possibilities also follow by intersecting I with the two affine triples above. Let S be the actual terminal eleven comparison signs, and μ the same multiplicity times the number of high-column signatures q that glue with the seven low pins through the terminal automaton. Then if d of the m ordinary blocks have opposite outer signs, the exact number of ordered t-pulse tuples with compatible signed syndrome is
    A_t(k,S,d)=Σ_(a,b,c) μ λ0^(m−d) λ1^d.
This formula is all weights and scales. The sum can use the same 6,561 absent/odd/even-positive low row-type states (eight types) and sinh/cosh exponential weights as the unsigned transfer. Isolated signs are immaterial. Equality-partition inversion from the unsigned note yields the distinct support count. In particular
    C_1=A_1, C_2=(A_2−n)/2, C_3=(A_3−(3n−2)A_1)/6.
These are distinct moment syndromes at weights≤3.

## Exact min and max across every comparison schedule for t=1,2,3

For k≥4, a maximum is always obtained with d=0, a minimum with d=m: adding a disagreeing ordinary block only removes compatible masks. Thus the optimization is finite over the 2,048 named terminal sign schedules. Number S encodes negative signs in increasing physical pin order with lowest bit first.

Write m=k−4. The exact counts are:

* **t=1:** min 2·2^m (S=656); max 9·2^m (S=44).
* **t=2:** max 38·4^m−8·2^m (S=318). Min 16·4^m−6·2^m (S=38) for m≤5; min 15·4^m+5·3^m−4·2^m (S=346) for m≥6. The minimum changes optimizer at n=1024.
* **t=3:** max (796·8^m+306·7^m+144·6^m−336·4^m+14·2^m)/6 (S=0, constant signs). Min is 40 at m=0 (S=664), 372 at m=1 (S=666), 2868 and 21288 at m=2,3 (S=358). For every m≥4 (n≥256), the min is (144·8^m+300·6^m−144·4^m+6·2^m)/6, S=356.

For example n=128:
    
| weight | unsigned | constant | alternating | minimum over signs | maximum over signs |
|---:|---:|---:|---:|---:|---:|
|1|80|56|32|16|72|
|2|4288|2048|1472|976|2368|
|3|147572|87037|31824|21288|87037|

This separates a single schedule, robust-for-every-schedule intersections, and extremal counts. Constant signs are not optimal at weights1,2, even though they are optimal at weight3.

### How all scales are certified (not fitted)
For each t≤3 all 2^(3t) low column assignments group into 8,36,120 exact (low syndrome, high image, rank, λ0,λ1) records. Across all terminal signs only 697 of the possible compound masks are needed. Construct the resulting exponential polynomials for C_t multiplied by t! exactly. To prove one candidate is eventually optimal against another, subtract the polynomials in the correct direction. If the highest nonzero base b has coefficient c>0, let D be the largest base of a negative term and A the sum of their absolute coefficients. At every m≥M with c b^M≥A D^M the difference is nonnegative. Check the finite earlier m directly. For the three maxima and single-pulse min, the proof certifies all 2,048 comparisons already at M=0. For the two-pulse min it certifies all tails at M=7, with m=6 already attained by the eventual optimum; for the three-pulse min every tail holds at M=4. All earlier counts are explicitly evaluated. This is an exact finite certificate for an infinite scale family.

[Verifier](https://github.com/eliottcassidy2000/math/blob/804a6c33b7d472fca20bb4bb224c6cd02da7649a/research/code/hadamard_gilbreath_signed_sparse_quadratic_all_scale_extrema.js).

## Archive connections

* [Three signed Collatz seams and longest dry runs](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/collatz-three-signed-seams-exact-period-and-dry-runs.md): a sign schedule changes actual simultaneous feasibility; a different optimising sign cannot be silently selected on each scale.
* [Two-hole lattice tomography](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/05-knowledge/results/riemann_two_hole_seam_tomography_20261211.md): the same scalar norm can hide a marked hole interaction; our single-hole seam retains two residue states while two holes reset them completely.
* [Chan–Pak all-one guard finite carry automaton](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/05-knowledge/results/kaczynski_chanpak_all_one_guard_finite_carry_automaton_20261211.md): exact finite-state compiler closes all lengths without selecting a depth cutoff. Here exponential-polynomial dominance, rather than a period cycle, certifies the exact sign optimizer eventually and all smaller scales separately.

This complements Parmenides's exact signed 128-slot affine-rank loss and Hardy's universal-sign intersection: neither an extremal schedule nor the intersection alone represents the actual prime signs. The next arithmetic step is to exploit Shannon's new signed primorial bracket and certify those comparison signs from coarser actual gaps.
