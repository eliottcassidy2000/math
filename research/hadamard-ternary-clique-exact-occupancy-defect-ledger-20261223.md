# Pass186 — exact occupancy defect ledger for the ternary staircase
Roots: anonymous fiber histogram partition TV, biased Boolean compression of trace fibers, balanced reflected trace fault distance. Pure mathematics.

For z>=3 zero-correlation rows of an odd-prime phase matrix, after clique dephasing every exterior column has symbol counts m_j. Write z=pk+r, 0<=r<p. Exact excess over optimally balanced column is
E_col= sum_j binom(m_j,2) - [p binom(k,2)+rk]
      = (sum_j (m_j-k)²-r)/2.
Indeed sum(m_j-k)=r. This integer is zero iff counts in {k,k+1}, and positive iff unbalanced. A balancing move from a count a to count b <=a-2 reduces it by a-b-1, so it is also a quantitative bound on the number of individual changes needed to balance that column (not a proof that such moves preserve pair correlations). Summing and using the exact pair counts of pass182 gives
sum E_col = [z(p-1)(n-(z-1)^2-1) -(n-z)r(p-r)]/(2p).

At p=3 the universal lower-order staircase is
n0(z)=(z-1)^2+1 if z≡0; z(z-1)+2 if z≡1; z(z-1) if z≡2 (mod3).
At this lower order the excess is exactly 0, 2(z-1)/3, 0, respectively. Hence for z≡0,2 **every** exterior column is balanced in any equality design. For z≡1, at most 2(z-1)/3 exterior columns can be unbalanced, regardless of the number of rows or pair correlations. If n grows by one admissible step of 3 the exact total defect grows by z when r=0 and z-1 otherwise. This sharply quantifies how a tiny staircase shift alters the admissible local charts. Existence at all lower orders is not asserted.

The z7 chart of pass185 has defect 4 and the z8 chart defect zero; the latter's perfect translation symmetry is not incidental. This is a concrete version of Shannon's named-coalition versus average observer distinction: the aggregate fixes the total integral correction, but not which columns own it. Gauss's near-optimal tree decoding could use the analogous defect ledger before choosing which named sites to refine.
