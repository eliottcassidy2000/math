# The 55-wing optimal reader has only one kind of nonzero bias

Continue [Kaczynski's optimal mean reader](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad): 56 binary masks on 55 indexed contacts, written as a sign matrix B with orthogonal columns and one common column sum s. Those conditions are exactly what matters for the all-tournament mean. We classify the possible common biases at this optimum and force the row-weight distribution in the biased case.

The columns have norm sqrt(56). The orthogonal complement has dimension one; its unit vector w has w_i²=1/56, since the 55 retained sign squares in row i account for 55/56 of the diagonal of their orthogonal projection. Thus adjoining c=sqrt(56)w completes B to a 56×56 Hadamard matrix, with c having entries ±1. Write t=Σ_i c_i, flipping c if necessary so t≥0. Parseval on the constant vector gives
55s²+t²=56².
Because s is even, |s|≤6. Up to global complement take s≥0. The possible square cases are (s,t)=(0,56),(2,54),(6,34); s=4 gives 2256, not a square. Expanding the constant vector in the column basis yields the integral row identity
56 = s R_i + t c_i,
where R_i is row i's sum in B. For s=6,t=34 a row with c_i=+1 would require R_i=22/6, impossible. So the only nonzero common mean is ±1/28.

When s=2,t=54, exactly one c_i is negative. It has R_i=55 (every contact is plus), and each of the other 55 rows has R_i=1 (28 plus and 27 minus). For s=−2 this statement is globally complemented. Conversely, take any normalized Hadamard matrix of order 56 with first column and a chosen row all plus, discard its first column, and negate the other 55 columns and then the chosen row in that retained matrix. Each column sum goes from zero to +2. This produces exactly the forced profile and proves attainability using the Hadamard construction in the cited note.

The statistical leverage is specific: the exact fair mean does not require fair marginal signs, yet at the optimal budget the only biased alternative reserves one extreme all-plus mask and forces every other mask to be middle-sized. This makes the difference between matching the mean and matching the distribution concrete without changing the original minimum.
