# Adaptive harmonic readings: 17, 121, and the two square-lift clocks

December 8, 2026. A working rule: treat a numeral as the start of several probes, not as the conclusion. Try a factorization, a geometric address, and a signed reading. Keep the coincidences that yield a reversible map, a family identity, or a failure with an explanation. In particular, increase modulus or activate another marked comparison before declaring two patterns the same.

## 1. The two-contact spectrum of the physical board

On the [marked 41-path board](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md), \(x,y\) record whether a path uses \(2\to4,3\to0\). The four counts are \((27,6,6,2)\). The four unnormalized [Walsh readings](https://arxiv.org/abs/2105.10386), obtained by summing \(1,(-1)^x,(-1)^y,(-1)^{x+y}\) over all paths, are
\[
 (41,25,25,17).
\]
The top sign keeps the 27 and 2 counts and subtracts the two sixes. The result \(17=s(39)\) survives a family test, but only under a precise arithmetic condition.

For odd \(r>1\) coprime to 3, use the balanced table
\[
 (2r+1,\ (r-1)/2,\ (r-1)/2,\ 2)
\]
and put \(n=3r\), the mass when both center labels are omitted. Its spectrum is \((3r+2,\,2r-1,\,2r-1,\,r+4)\). With \(s(n)=\sigma(n)-n\),
\[
 s(3r)-\widehat N(1,1)=4\big(\sigma(r)-r-1\big).
\]
Thus the harmonic/aliquot equality holds **exactly when \(r\) is prime**, and failure measures four times the sum of the nontrivial proper divisors. The combinatorial table is a probe proposed from the first example, not a claim of physical tournament realizability for every \(r\). Also, 25 is the actual single-contact harmonic here; its being the count of primes below 100 is a lead, not an identity in general.

There is a geometric reason for this family of tables. At odd depth \(d\ge3\), take \(r=R_d(3)=(3^d-1)/2\). Then \(2r+1=3^d\) is the affine patch in \(\mathrm{PG}(d,3)\); its infinity plane has \(r\) points. Mark one, placing its two named copies at the center. The others can split into two equal arms: in coordinates \([x:y]\) on the infinity plane, use a linear map \(J\) on the even-dimensional complement with \(J^2=-I\), fixing the distinguished axis. Its induced permutation on the remaining points has only 2- and 4-cycles; alternate on each cycle. This is a family at every odd dimension, but the **old binary cross** has the right size only at \(d=3\) among \(d\ge3\): its arms have \(2^d-2\) each, whereas the projective arms have \((3^d-3)/4\) each. The two expressions agree at 3 and the projective one grows strictly faster thereafter.

| Depth | Ternary repunit \(r\) | Top harmonic \(r+4\) | Aliquot \(s(3r)\) | Defect |
|---:|---:|---:|---:|---:|
| 3 | 13 | 17 | 17 | 0 |
| 5 | \(121=11^2\) | 125 | 169 | 44 |
| 7 | 1093 | 1097 | 1097 | 0 |
| 9 | \(9841=13\cdot757\) | 9845 | 12925 | 3080 |

The depth-five failure isolates the single extra divisor 11. At depth nine the inherited depth-three factor 13 is forced by \(R_e(3)\mid R_d(3)\) when \(e\mid d\); the other factor 757 is prime. Unlike a bare observation about 17, this test has both a negative and positive control.

## 2. Follow the arithmetic out of the successful seventh level

The prime \(1093=1111111_3\) is also the classical [base-2 Wieferich prime](https://math.dartmouth.edu/~carlp/PDF/paper111). The two facts have different meanings, which become exact at \(p^2\). With \(p=1093\), the orders of \(2,3,3/2\) are respectively \(364,7,52\) modulo \(p\), and \(364,7651,56836\) modulo \(p^2\). The 7-phase of doubling is canceled by tripling in the ratio mod \(p\): \(2^{52}=3^{52}=27\bmod p\). At the next layer the cancellation leaves \( (3/2)^{52}=1+171p\bmod p^2\). Thus the doubling period is still flat while the relative clock buys a full new \(p\)-phase.

The apparent binary repeat in \(1092\) leads to a second reversible address. \(1093-1=4\cdot273\) with \(273=1+16+16^2\). On nonzero residues mod 1093, quotient by the subgroup of order four. This gives a cyclic 273-label chart, which can label the Singer points of \(\mathrm{PG}(2,16)\). It projects the periods \(364,7,52\) to \(91,7,13\); it is not a projective incidence isomorphism with the ternary geometry. The other classical Wieferich prime gives a counterpoint:
\[
 3511-1=6\cdot585=6(1+8+8^2+8^3)=6\cdot9\cdot65.
\]
The order-six quotient labels the 585 points of \(\mathrm{PG}(3,8)\). Here periods \(1755,270,3510\) project to \(585,45,585\); the ratio sweeps the entire projective clock rather than a 13-cycle. [Singer's theorem](https://doi.org/10.1090/S0002-9947-1938-1501951-4) supplies the point labels, not a geometric interpretation of every arithmetic multiplication outside the cyclic label action.

For both primes the binary flat region has exact depth two. The following three residues certify all higher lifts by the usual binomial valuation argument:
\[
\begin{array}{c|rrr}
p & (2^{o_2}-1)/p^2\bmod p & (3^{o_3}-1)/p\bmod p & ((3/2)^{o_R}-1)/p\bmod p\\\hline
1093&891&2&171\\
3511&1781&1621&7
\end{array}
\]
Here the \(o\)'s are periods at \(p\); the corresponding powers are evaluated modulo \(p^3,p^2,p^2\). For a unit \(u=1+cp^e\bmod p^{e+1}\), \(p\nmid c\), the valuations come from these nonzero coefficients, and each multiplication of the exponent by \(p\) adds exactly one digit of divisibility.

## 3. The cross-level lesson

The two-contact sign is not a liability to average away. It is the reading that exposes the difference between an independent prime and a repeated or inherited prime factor in this chart. Conversely a common period in the first residue view does not imply a common lift: the binary and relative clocks react differently at 1093 even though their first-layer phases cancel. The method is to *choose the sign or modulus after seeing what the current comparison erased*, and then prove exactly which distinction the new probe reads.
