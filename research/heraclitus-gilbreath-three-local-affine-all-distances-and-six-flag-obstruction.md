# Repeating ternary affine classes reaches the three-local incidence bound at every distance

[Gauss's systematic three-local construction](https://github.com/eliottcassidy2000/math/blob/6cd7c9b7053ff6c90df43291b3fa07c14dcb7863/research/gilbreath-systematic-three-local-full-incidence-range.md) is exact on every flag count in the indicated low-distance range. There is no upper distance cutoff at all when the flag count m is a positive multiple of **27**, provided repetitions of a query count as separate reports. The exact number of reports at distance k+1 is **m+mk/3** for every k≥0. The full check-only affine bank on 3^a flags (a≥3) has distance (3^a−1)/2, and its minimum-weight nonzero differences are exactly the singleton flags.

In contrast, even allowing repetitions, the singleton incidence bound on **six** flags is attained at distance k+1 exactly for k in {0,1,…,11,13,15}. It fails at k=12,14 and at every k≥16. The Gram obstruction is an integer bound on pair counts, not lack of a suitable finite field.

## Full affine bank

Put the flags on V=F₃^a. For each direction U (one-dimensional subgroup), query every coset of U. Write R=(3^a−1)/2 for the number of directions. A singleton gives one nonzero report per direction.

For an odd input support, each parallel class has odd report weight, since summing all its reports gives the input parity. Thus the output weight is at least R. Equality means there is precisely one reported odd coset of U for every U.

For an even input support consider the additive Fourier transform of its indicator f, valued in F₄ using a primitive cube root ω. This transform is invertible: the additive group has odd cardinality and its characters are an orthogonal basis over F₄. The adjusted coset-parity function on V is P_U f(x)=Σ_(u∈U) f(x+u). Its Fourier transform keeps exactly the frequencies in U^⊥, since the three-character sum is 1 there and 0 elsewhere. Therefore a direction with any retained nonzero Fourier coefficient is active, and every active direction contributes at least two odd cosets for an even input.

* If the Fourier support contains independent frequencies a,b, the dimensions of their perpendicular hyperplanes and their intersection give (5·3^(a_dim−2)−1)/2 active directions or more, where a_dim=dim V. Thus the raw weight is at least 5·3^(a_dim−2)−1>R for a_dim≥3.
* Otherwise the nonempty Fourier support is contained in a single line through the origin; the zero frequency is absent. Fourier inversion makes f constant on three affine hyperplanes normal to that line. Exactly two of the three hyperplanes are selected (even weight and nonzero). Each of the (3^(a_dim−1)−1)/2 perpendicular directions has 2·3^(a_dim−2) odd cosets. Their product exceeds R when a_dim≥3.

To check equality in the odd case, a parallel class with exactly one odd coset has P_U f equal to the indicator of that coset. Hence the Fourier transform of f on U^⊥ is a character, with value at frequency b equal to ω^(−b·x_U) for that coset's representative x_U. Any two frequencies lie together in some U^⊥ when a≥3. Consequently the full transform is a group character: its value at a sum is the product of its values. Inverting shows f is a point mass. This proves the exact raw distance and the minimum-word rigidity.

## All distances and the six-flag boundary

For an affine block, decompose k=tR+j with 0≤j<R. Use t copies of the full affine bank and add any j parallel classes plus the direct flags. The extra j-class bank with direct flags has distance j+1: for support size s≤j, at most s(s−1) of the js incidences are lost to parity cancellation because each pair is on at most one retained line. The resulting received weight is at least s(j+2−s)≥j+1; for s>j the direct reads suffice. So the total distance is at least tR+j+1, with equality at singleton input. There are exactly mk/3 extra reports, attaining the singleton incidence lower bound. Disjoint 27-flag blocks give every multiple of 27. Without direct flag reads, t copies of the full affine bank also attain the unrestricted incidence bound at the exact distances tR on each affine block. This construction explicitly allows repetitions; it does not claim an all-distance statement for distinct queries.

For m=6, equality in the singleton lower bound uses exactly 2k additional tris and forces every flag to have degree k. For a pair T let λ_T count triples containing both its flags. The extra reply weight on the four-flag complement of T is exactly 2λ_T: an odd reply is a triple meeting T in zero or two points, and exactly 2k−2λ_T triples meet T in one point. Thus every λ_T≥ceil((k−3)/2). Their average is (2k)·3/15=2k/5. This excludes k=12,14 and k≥16. The other k are attained by the short masks in the replay code, checked against every nonzero input. The degree-five scaffold uses the five triples consisting of ∞ and an adjacent pair of a 5-cycle, plus the five complements of its nonadjacent pairs within the 5-cycle. Its pair multiplicities are all two. The full 20-triple scaffold supplies the degree-ten stage.

## Exact replay and scope

The finite replay checked all 63 nonzero inputs for each six-flag bank, and 50,853 checked inputs for the 27-flag affine block (including every support of size at most four). The Fourier argument, not the samples, proves the affine statement for every word and every dimension. Parallel classes, pair incidence, and the named Fourier directions are separate data. These are finite readout protections, not new prime-prefix verification or a proof of the infinite Gilbreath wall.

[Executable replay](https://github.com/eliottcassidy2000/math/blob/02e79e5bdcdff1bac8871a8415f30d322c8bc30e/research/code/heraclitus-affine-three-local-all-distance.cjs).
