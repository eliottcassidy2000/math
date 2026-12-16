# Explicit finite-wrap Petersen banks for the fixed-gap Collatz rails

The [33-wrap exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) concerns one literal product whose parity changes at *exactly* its two named scales. At the other end, the [general CRT realization](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-literal-merger-products-realize-finite-query-matrices.md) realizes arbitrary fully calibrated binary matrices but can use a very large CRT modulus. Here are two elementary quantitative upper bounds: **18,432 wraps** for exact one-cell supports, and **55,296 wraps** for a bank that calibrates true edge receipts using two separate literal cells per edge. The second upper bound is for paired reads, not a single-cell upper bound for the stronger zero-background model.

Use the actual distance-12 merger progressions on either rail, \(m_i\equiv r\bmod1536\), \(r=297\) or \(1227\), with rival order \(m_i+12\). All sufficiently large such orders are genuine. A square has cap \(W\) here if every product it can address is strictly below \((W+1)\min_i m_i\), the same convention as the exclusion.

## Exact literal supports (arbitrary background): 18,432

Take ten factors \(a_i=4609+512i\), \(0\le i<10\). Each factor has a prime greater than 9; one may take \(11,569,43,1229,317,67,7681,2731,1741,13\), respectively. No such prime of \(a_i\) divides another \(a_j\), since it would then divide \(512(i-j)\). In particular \(a_\ell\nmid a_i a_j\) for three distinct indices.

For a large integer \(T\), put \(U=1536T+1\), \(V=1536T+r\), \(M=UV\), and \(m_i=a_i M\). Because \(3\mid r\) and all \(a_i\equiv1\bmod512\), these orders have the desired residue. For edge \(ij\) take the single product \(P_{ij}=a_i a_j M\), via coordinates \((a_i U,a_j V)\). It lies precisely at a quotient boundary of both smaller orders \(m_i,m_j\). For sufficiently large \(T\) the quotients at \(m_i,m_i+12\) are \(a_j,a_j-1\), and likewise at \(j\), so each pair changes parity. At any other scale \(\ell\), the rational quotient \(a_i a_j/a_\ell\) has a fixed nonzero fractional part; increasing \(M\) makes the two quotients equal. Hence the support is exactly \(\{i,j\}\), even for adjacent Petersen spokes. All 45 possible edge products are distinct by the private primes. Select any desired literal edge subset, including Petersen.

The square radius \(a_9 V\) gives limiting maximum quotient \(a_9^2/a_0=18432+1/4609\), so for all sufficiently large \(T\) its products are below \(18433m_0\). This makes a completely explicit upper bound on the exact-support wrap problem, but the raw background at other scales need not be common.

## Baseline-free edge receipts from separate product cells: 55,296

Use \(c_i=13825+1536i\), \(0\le i<10\), with private primes greater than 9 selected as \(79,15361,61,18433,19,11,23041,3511,26113,43\), respectively. Set \(U=1536T+1,\ V=1536T+r+1,\ N=UV\), \(m_i=c_i N-1\). Then \(m_i\equiv r\bmod1536\). For edge \(ij\), use
\[
 P=c_i c_j UV,\qquad P'=c_i c_j(U+1)(V-1).
\]
Both are literal cells. Note \(P'-P=c_ic_j(r-1)>0\). In either selected smaller order, both products have quotient \(q\) (\(q=c_j\) at scale \(i\)), for large \(T\). In its larger rival \(m_i+12=c_i N+11\), \(P\) has quotient \(q-1\) but \(P'\) has quotient \(q\), since \(c_ic_j(r-1)>11c_j\). At every nonselected scale the rational quotient has nonzero fractional part, so all four quotients (two products and the two rival orders) agree there for large \(T\).

For any odd order \(m\) a residue parity, XORed with the known parity of the product, is the quotient parity. Thus XORing those two corrected reports gives zero on **every** smaller table and the endpoint incidence bit on each larger table. No hidden-scale-dependent calibration is needed. Products from different edge pairs stay distinct because their leading slopes are distinct by the private primes, and the two products of each pair are unequal. Therefore one erroneous physical report can spoil at most one derived edge receipt. This is two literal reads per edge, not an attempt to count two as one. The same argument handles any fixed report fault allowance on disjoint edge pairs.

The whole square can use radius \(c_9 V\), with limiting quotient \(c_9^2/c_0=55296+1/13825\). The stated cap is hence 55,296 for all sufficiently large \(T\). This achieves a calibrated Petersen reader with an elementary square aperture and controlled exact wrap count, but does not tell whether 33 wraps suffice or how small a single-cell calibrated bank can be. None of these graph receipts implies a Collatz recurrence theorem.
