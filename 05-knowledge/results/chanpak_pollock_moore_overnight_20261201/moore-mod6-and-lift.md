# Simultaneous binary and ternary projections of the fifty contact words

The fifty normalized rows developed from the ten seeds in the accompanying JavaScript replay meet all 45 difference quotas modulo 6 on the degree-57 Petersen shell with gains (36,37,0,10,9,0). Specifically, each pair's six counts equal 9 minus the multiplicities of its four old route shifts reduced modulo 6. This uses the **same** fifty words for the two projections. Projecting further to 2 and 3 therefore commutes with all pair tests. The labels are the ten lexicographic pairs from {0,1,2,3,4}, and the word rotation is induced by adding 1 modulo 5 on those labels. After each rotation subtract new coordinate 0. Repeating it five times on each seed gives fifty distinct normalized words. This is not yet a list modulo 54 or a remote-edge construction.

## Next exact lift: 6 to 18

Maintain the C5 development and write a lifted seed coordinate as a_i+6z_i with 0≤a_i<6 and z_i∈F3, taking z_0=0. There are 90 high digits. Group the differences for an oriented pair orbit into the six old residues r mod 6. For a slot with low difference a_j−a_i, the high digit is

    ((a_j−a_i−r)/6 + z_j−z_i) mod 3,

where the first term is a known integer carry. Its bucket must have the required number of each high digit; those are read off from the old shell route shifts reduced modulo 18. There are 54 buckets (nine pair orbits times six low residues), 36 with a permutation of the histogram (2,3,3), and 18 with (3,3,3). Equating the sums of high digits modulo 3 gives a 54-by-90 affine system of rank 46 and nullity 44. It is consistent for the displayed mod-6 seeds but does not settle the exact lift. The Python filter regenerates the equations, the row-reduced system, and the exact histograms and slots.

An alternative constraint after passing the linear test is to prescribe the sum of squares of each bucket's high digits in F3, and require that all three high digits occur. Indeed the linear moment and squared moment determine each count modulo 3 because 2 is invertible; the target counts 2 and 3 are respectively the smallest *positive* integers of their residue class. Thus strict positivity of each count, together with the unchanged total, forces the exact target histogram. This is an exact quadratic-plus-nonvanishing formulation, not just a modular test.

The optional SMT script encodes the full histograms rather than the relaxation. It uses the available native Z3 library directly. Timeout is an unresolved run, not infeasibility.
