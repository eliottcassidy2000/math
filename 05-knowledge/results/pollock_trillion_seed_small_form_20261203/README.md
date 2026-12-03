# Pollock: a trillion seed and a small-form modular tail

Every positive integer through **33,009,389,964,352,340,170,898,560,733,653,163,468** is a sum of at most seven positive octahedral numbers. Every integer **\(N>\exp(6{,}667{,}520)\)** is a sum of seven positive terms. If \(5\nmid N\), the upper threshold is \(\exp(4{,}927{,}520)\).

There is a stronger threshold, **\(\exp(562{,}520)\)**, on the residue classes described below. They comprise more than 99.99983% of the residue classes modulo the product of the twelve listed primes. This does not fill the finite gap, and the small-form branch by itself misses explicit infinite progressions.

## 1. Trillion-height four-summand seed

The bitset for sums of at most three terms can be constructed by shifting a sorted array of pair sums, not by streaming a full two-term bitset. For each tile, use the pair sums in the interval that a third summand translates into the tile. Including 0 in the summand list represents “at most”. The full-memory [seed](seed.cpp) verifies the whole four-term layer through \(64{,}000{,}000{,}000\); it has the same 46,431 holes, maximum 65,285,683, and the same SHA-256 **559eb5cc4b570002475793c110ef0a0fc9d31316c6d140d660bfccd512c16beb** as the 32-billion list. The three-term layer at this height has 53,772,309,725 holes.

The [segmented verifier](segmented.cpp) uses the same three-term computation but retains only one output block and a left overlap per thread. In the fourth step we test only the first 512 positive octahedral summands, plus zero, so no right overlap is needed and the left overlap only needs to cover the largest tested summand. This is a sufficient coverage test, not an exact four-term census on a block if it prints survivors. It reports **zero survivors** on both \([64{,}000{,}000{,}000,256{,}000{,}000{,}000]\) and \([256{,}000{,}000{,}000,10^{12}]\). Thus the list below the trillion endpoint is exactly the earlier list.

The [predecessor-window proof and replay](../pollock_overnight_euler_and_16b_cover_20261203/) use that entire four-term hole list. Replaying the 210,798,508 exceptional checks, and then the same 5/6/7 lifts, gives:

| Budget | Last large index | Inclusive endpoint |
| --- | ---: | ---: |
| 5 | 707,084 | 235,680,479,880,128,444 |
| 6 | 343,278,661 | 26,968,026,561,990,563,371,501,905 |
| 7 | 3,672,058,452,828 | 33,009,389,964,352,340,170,898,560,733,653,163,468 |

The five- and six-term rows retain their previously certified small exceptions. The seven-term row has none.

## 2. Summing the level weights instead of replacing each by the maximum

Retain [Brady's construction and its quaternion moment bounds](https://arxiv.org/html/1509.04316v2), and the [two-form proof](../pollock_two_forms_and_32b_cover_20261203/). Here \(M\) is the quaternion norm, \(L=\log M\), \(U=L+12510\), \(\beta=3/16\), \(H=M^{1/2-\tau}\), and \(K_0=(16/3)^{13}\). At the \(j\)th 5-adic level and divisor \(g\mid 4M\), the available \(k,d\) satisfy \(k\le X=6H/(5^jg)\) and \(d^2k\le Y=4M5^j/(5^sg)\). Thus \(\sqrt{XY}\le 2\sqrt6\,H/g\). The level is inactive if \(X<1\).

In the first main term, keep \(\log X\) in the squarefree harmonic estimate. The preceding small-prime sieve and the same shift inequalities bound the harmonic factor by \(0.61(U/2-j\log5)\), since \(\log X\le L/2+\log6-j\log5\). In the second main term, replacing \(\log K(d)\) by \(\log X\) in the inner harmonic fourth power gives the weight \((U/2-j\log5)^4\) in place of \((U/2)^4\). Sum the decreasing positive weights by their value at 0 plus their integral:
\[
 \sum_{j\text{ active}} (U/2-j\log5)
 \le U/2+\frac{U^2}{8\log5}<0.079 U^2,
\]
\[
 \sum_{j\text{ active}} (U/2-j\log5)^4
 \le (U/2)^4\left(1+\frac{U}{10\log5}\right)
 <0.063 (U/2)^4 U .
\]
The same shift absorbs the harmonic constants: the squarefree bound uses \(\beta_{\rm sieve}/\alpha_{\rm sieve}\), and the inner fourth-power bound uses \((128/3)\beta_{\rm sieve}(1+\sum_{p\le239}\log(p)/(p+1))/\alpha_{\rm sieve}\), with the same small-prime products as in the preceding certificate. Dropping \(-\log g\) from the two weights is harmless. The two main terms therefore gain the multipliers 0.079 and 0.063, respectively, over the two-form certificate.

## 3. A smaller positive-error term by keeping the \(d^{-2}\) decay

In the progression error for \(d<f\), do not replace \(K(d)=\min(X,Y/d^2)\) by \(X\) before summing. Its leading error factor is bounded by
\[
 \sum_{1\le d<f} K(d)^\beta
 \le \min\left(f X^\beta,\frac{f^{1-2\beta}Y^\beta}{1-2\beta}\right)
 \le \frac{f^{1-\beta}(XY)^{\beta/2}}{\sqrt{1-2\beta}}.
\]
The first bound is immediate; the second component of the minimum follows by integration of the decreasing \(d^{-2\beta}\), and the last bound uses the geometric mean. In the divisor sum over \(f\le F=(4M/g)^\beta\), \(\sum \tau(f)^2 f^{1-\beta}\le F^{2-\beta}(1+\log F)^3\). The other progression logarithm is also bounded by \((L+12)^3\). The resulting \(F^{2-\beta}(XY)^{\beta/2}\) gives exponents \(M^{111/256}g^{-135/256}\). Including the two \(K_0\)'s, the exterior factor 2, \(4^{2\beta-\beta^2}\le4\), \((2\sqrt6)^\beta<6\), and \(1/\sqrt{1-2\beta}<1.3\), the prefactor is less than \(e^{49}\). There are fewer than \(L+12\) active levels.

In the remaining \(g\)-sum, the \(p^e\) Euler factor is
\[
 1+\sum_{i=1}^e 2(i+1)p^{\lfloor i/2\rfloor-135i/256}.
\]
At 2 it suffices to take \(e=3\); 5 is excluded. At odd \(p\ne 5\), multiply by \(p^{-29e/500}\) and maximize. The replay checks exponents 1 through 12 individually and uses the full tail series with the penalty for 13 for higher exponents. With \(x=p^{-7/128},y=p^{-135/256}\) the full series is \(1+4x/(1-x)^2+2x/(1-x)+4y/(1-x)^2\). For \(p>250000\) the factor after penalty is at most 1 by monotonicity and the boundary check. The proof groups larger primes by a common lower boundary, uses outward integer bounds for \(x,y\), and sums the primewise log upper bounds; the result is below 3100. Undoing the penalty costs at most \(M^{29/500}\).

The three upper bounds on \(S\) are thus
\[
\begin{split}
 S_1&\le \frac{0.079(0.61)(0.00836)e^{68.73}}{8!}
 U^{10}M^{1/2-\tau+1/2000000},\\
 S_2&\le \frac{0.063(0.6084)^2e^{71.18}}{(4!)^2}
 U^9M^{1/2-\tau+1/2000000},\\
 S_3&\le e^{3149}(L+12)^7M^{111/256+29/500}.
\end{split}
\]
As in the preceding proof, compare \(2b+b\sum a_i\) with 1. The same graph bounds for \((57,77,97)\) and \((69,77,109)\) now pass at \(L=3{,}285{,}000\) and \(4{,}445{,}000\), respectively. The positivity and scale arguments of the two-form proof are unchanged, and apply with \(3L/2+20\) in both cases.

## 4. A new scale family with coefficient triple \((19,23,27)\)

For each prime \(p\) in the list below put
\[
 A_p=\{O(x)\bmod p: x\in\mathbb F_p,\ 6x^2+1\ne0\bmod p\},\qquad O(x)=(2x^3+x)/3.
\]
If \(N\bmod p\in A_p\), permit scales \(T=2^k p^j\) in place of the old \(2,3\)-smoothness. In \(O(u)\equiv N-B(T)-4Tm_0\bmod16T\), the right hand side is \(N\bmod p\) whenever \(p\mid T\). The regular root modulo \(p\) lifts to every exponent of \(p\) dividing \(T\). At 2 the cubic lifts bijectively. There is no extra 3-adic factor in the modulus. CRT consequently supplies a class for \(u\bmod16T\), not \(48T\).

Use \(r=19\cdot23\cdot27\) and the two prescriptions \(m_0=r\bmod4\) and \(m_0=2\bmod4\), so the resulting two \(M=rm\) have different squarefree parts. To get both \(M\)'s in \(\{\pm1\}\bmod5\), choose \(T\bmod5\) as follows for \(N\bmod5=0,1,2,3,4\): \(2,2,4,1,3\), respectively. For each \(m_0\), the allowed positions in the \(16T\)-progression have maximum cyclic gap two modulo 5 (the replay checks all five). This gives a positive \(u\le32T\) and \(M\) in a permitted residue.

Require \(73519<N/T^3<79047\). These endpoints leave room for the linear terms of \(2\sum O(a_iT)\), for \(O(32T)\), for \(m>e^{375000}\), and for \(m<19^3T^2\). The resulting inequalities and positivity are the same paired-index calculation as before. For each \(p\), a ratio \(p^x/2^y\) is \(1\bmod5\) and lies strictly between 1 and \((79047/73519)^{1/3}\); its \(K\)th power exceeds 16. Start below the upper scale edge with a power of 2 in the prescribed residue and apply at most \(K\) steps of the ratio. The exponents of 2 remain nonnegative when \(\log N>562520\). Exact choices \((p,x,y,K)\) and the inequalities are included in [cutoff.py](cutoff.py).

The quaternion \(R=19+34i+61j+81k\) has norm \(r\); the orthogonal basis is verified in doubled Hurwitz coordinates in [witness.py](witness.py). Signed coordinate permutations give 48 good classes on just **17,280 sites** (4,320 rotation orbits on directed states). The rounded 100-step comparison certifies \(-\log_5 q>0.0016342\), and the same preceding collision/class-number proof now works at \(L=375000\). This establishes the claimed bound for all eligible residues.

| \(p\) | 7 | 13 | 17 | 19 | 29 | 37 | 41 | 47 | 53 | 59 | 71 | 89 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(|A_p|\) | 5 | 9 | 11 | 13 | 19 | 25 | 27 | 31 | 35 | 39 | 47 | 59 |

No fast branch applies precisely when \(N\) avoids \(A_p\) for every listed prime. The exact fraction of missed residue classes for that rule is
\[
 \prod_p(1-|A_p|/p)=\frac{286654464000}{171555066245732377}
 <0.000001671 .
\]
The large-height theorem still covers all residues above the stated universal threshold. The missing residue classes are a limitation of the fast scale family, not proposed counterexamples to Pollock. For example the entire progression \(351406013264650060\pmod{6004427318600633195}\) misses all twelve tests and is divisible by 5; the code builds it by CRT from the least missing residue at each prime.

The same obstruction has a Galois description. At any prime \(p>3\), \(N\bmod p\notin A_p\) is equivalent to irreducibility of \(2x^3+x-3N\) modulo \(p\). A reducible cubic over a finite field has a root; if it only presented a repeated root, the third root is simple unless the cubic is a triple power. A triple root is impossible here since the first two derivatives cannot both vanish. At primes not dividing the discriminant \(-4(2+243N^2)\), the obstruction says exactly that Frobenius acts as a 3-cycle on the roots. Thus replacing the fixed prime bank by a height-dependent one would require a prime giving a fixed point **and** an admissible scale in the narrow window. Merely adding a fixed finite bank always leaves some residue progressions if every added prime has a nonempty bad set.

## Reproduce

    python3 witness.py
    node graph.js
    python3 cutoff.py
    g++ -O3 -march=native -fopenmp seed.cpp -o seed
    g++ -O3 -march=native -fopenmp segmented.cpp -o segmented
    OMP_NUM_THREADS=8 ./seed 64000000000 > holes64.txt
    tail -n +3 holes64.txt | sha256sum
    OMP_NUM_THREADS=8 ./segmented 64000000000 256000000000 512
    OMP_NUM_THREADS=8 ./segmented 256000000000 1000000000000 512
    { head -1 holes64.txt; echo 'o 1000000000000 4 46431 65285683'; tail -n +3 holes64.txt; } > holes.txt
    g++ -O3 cover.cpp -o cover
    ./cover holes.txt

The full-memory seed uses a bit over 8 GB. The subsequent segmented checks only keep the live block, left overlap and shared sorted pair list. The re-headered hole list is justified only after both segmented runs report zero survivors.
