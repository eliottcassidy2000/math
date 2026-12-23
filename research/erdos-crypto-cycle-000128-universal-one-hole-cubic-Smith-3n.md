# 000128 — universal one-hole cubic residue histogram Smith law: Z/3 × Z/n

Cycle 195/223. Independent discrete mathematics. Five's Smith15 and seven's Smith21 are not isolated. The full one-excluded-residue triple incidence has a closed presentation for every cyclic order n≥5, including composites and nonunit excluded residues.

Let A=Z/n minus one named residue t. Columns of M are unordered three-element MULTISETS (repetitions allowed) in A with sum0 modulo n; a column records integer multiplicity of each of the n−1 residues. Then
coker_Z M ≅ Z/3 × Z/n.
In particular rank M=n−1 and the nontrivial Smith factors are 3n if 3∤n, or 3,n if 3|n. All other factors equal1. The integer trade lattice rank equals number of columns minus n−1.

## Short group-presentation proof
Shift labels by t, so allowed indices a=1,…,n−1, triple sum condition a+b+c≡s=−3t mod n. Let e_a be the free generators modulo the triple relations. For 1≤a≤n−2 set d_a=e_(a+1)−e_a. For any a,b in this index set, if c≡s−a−b−1 is nonzero, both triples (a+1,b,c) and (a,b+1,c) are allowed with sum s. Subtract their relations to obtain d_a=d_b. Only b≡s−a−1 is excluded for each a. The comparison graph is complete minus at most one edge at each vertex, hence connected since n−2≥3. Thus all increments equal d and e_a=e₁+(a−1)d.

Every integer between 3 and 3(n−1) is realized as a sum of three indices 1,…,n−1. This interval contains at least 2n consecutive integers for n≥5, so choose two allowed triple sums differing by n. Subtract the corresponding relations to get nd=0. Put g=e₁−(t+1)d. Each generator is g+(t+a)d. Any triple relation now gives 3g=0, since its actual residue sum is a multiple of n. Consequently the group is a quotient of Z/3×Z/n. Conversely e_a↦(1,t+a) maps all relations to zero and is onto: adjacent differences generate (0,1), then any e_a supplies (1,0) after subtraction. Thus there is equality, with no further hidden integral torsion. This proof is not a field rank argument and needs no minors or enumeration.

## Exact column count by S₃ Burnside
Let g₃=gcd(3,n), h₂=#{a mod n : 2a=−t}. Let δ=1 if 3t=0 else0. Ordered allowed triples count n²−3n+3−δ by inclusion-exclusion. A transposition fixes n−1−h₂+δ allowed triples (two entries=d, third=−2d). A 3-cycle fixes g₃−δ allowed triples. Burnside yields
U(n,t)=(n²−3 h₂+2g₃)/6.
All δ terms cancel. For odd n, h₂=1 regardless of t. For even n, h₂=2 when t even and 0 when t odd. This is an exact count of unordered types, not ordered physical incidences.

The kernel dimension therefore is U−n+1. At prime p>3,
dim ker M=(p−1)(p−5)/6.
At p=5 zero (true histogram rigidity), p=7 two, p=11 ten, p=13 sixteen. At n=9 there are fourteen types, rank eight, kernel six and Smith nontrivial 3,9; at n=27 there are 122 types, rank 26, kernel96 and Smith nontrivial 3,27. This is a general rank/torsion dictionary for the cubic residue shadow of additive semimagic prime guard carriers. It explains why five is the last prime with complete type rigidity, while composite multiples of three retain a separate named ternary torsion direction. It does not assert any distribution of actual primes or prove Andrica.

## Fresh roots
* [Frieze higher pivot pairing histogram Smith recovery](./frieze-higher-pivot-pairing-histogram-recovers-visible-smith-type.md): the complete named histogram, not a single field rank, reads the integral torsion.
* [Pascal-slope Farey carrier](../07-reflections/pascal-slope-additive-basis-farey-carrier-codex-s169.md): differences of adjacent additive labels generate the common linear direction.
* [Paley-seven translation fixed optimal ideal count](./ramanujan-paley-seven-translation-fixed-optimal-ideal-count.md): separate symmetry counting from the physical incidence kernel; Burnside cancels the exceptional fixed label here.
* Hardy's 27→81 separating-coloring saturation and Fermat's prime-distance criterion distinguish true integer ranks from marked field aliases. The present result is an all-n Smith theorem for a separate residue presentation, not an identification with A000568.
