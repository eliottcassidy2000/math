# The central-volume seam in modular square binary matrices (rotation 215)

Source [215, flows and orientations](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/README.md). Independent complete-bipartite margin problem, the square-board counterpart of the tournament score threshold.

Let p>=3 be odd, prescribe n row residues and n column residues modulo p with common total residue tau. A binary n-by-n matrix is the desired marked lift.

**Central-volume theorem.** For n>=2p, every such residue pair has a binary lift whose total number of ones is the integer T congruent tau nearest n²/2 (either one in a tie). This uniform central-volume assertion fails already at n=2p-1. If the total is allowed to vary, the unrestricted sharp threshold is bracketed between 2p-2 and 2p; the exact lower endpoint is verified for p=3,5, not claimed for all p.

Proof. Independently choose row and column integer lifts with sum T minimizing sum of squares, as in [213](https://github.com/eliottcassidy2000/math/commit/cd2b955b4d87f65ae157d181ee5c2913bdbc354b). Each range is <=p (transfer p from high to low if gap>p). Write mu=T/n=n/2+delta/n where |delta|<=p/2. For any i rows I, their sum is at most i*mu+p*i(n-i)/n: compare average of the chosen and unchosen entries. For any j columns J, their sum is at least j*mu-p*j(n-j)/n. The binary matrix flow criterion is that row sum on I minus column sum on J be <=i(n-j) for all I,J. Its slack is at least
    (i-j)^2/2 - delta(i-j)/n
    + (1/2-p/n)[i(n-i)+j(n-j)].
For n>=2p the last term is nonnegative, and the first two are nonnegative by integrality of i-j and |delta|/n<=1/4. These cut inequalities include all row/column bounds 0..n and give a single integral binary board by max flow.

**Sharp central failure at n=2p-1.** Prescribe every row and every column residue r=(p-1)/2. The only possible individual margins are r,r+p. Both nearest allowed totals T are n*r+p*k for k=p-1 or p (equidistant from n²/2). For either k there are k large margins on each shore. Choose I and the complement of J in the usual Gale-Ryser inequality so the first k rows have sum k(r+p); the columns permit at most k*min(k,r+p)+(n-k)*min(k,r) = k²+(n-k)r. The difference k(p-k)+(2k-n)r is positive (at k=p-1: r; at k=p: r). Thus both central totals fail. This does NOT rule out other volumes, e.g. p3,n5 allows margins at another k.

**Unrestricted lower bound.** At n=2p-3, all column residues p-1 force every column exactly p-1. Prescribe p row residues p-2 and the rest p-1. Both are forced lifts (adding p exceeds n), and the totals differ by p, so the modulo condition holds but a binary lift is impossible. For n>=p, universal square coverage is monotone: on expanding n to n+1 fix the corner bit, choose the new row and column subwords independently with their required sums modulo p (n>=p-1); the remaining old margins are compatible and then covered. For n<p, either a residue cannot be achieved or, at n=p-1, a zero column word forces all rows zero even though nonzero compatible row residues exist. Thus 2p-2 is necessary.

Exact finite census of unordered pairs of compatible residue multisets, using all possible totals and minimal-spread lifts, followed by Gale-Ryser:
p3, n=2,3,4: total 9,22,45; failures 3,2,0.
p5, n=4,5,6,7,8: total 525,1651,4515,11055,24750; failures 393,777,363,7,0.
At n<2p the minimal-spread lifts are obtained by upgrading the smallest eligible residues first. For fixed total this majorizes no other lift: exchanging one upgrade from a larger residue to a smaller reduces spread, and the cut constraints become weakly easier when either shore becomes more balanced. At n>=2p the theorem dispenses with this scan.

Archive roots: [two-sided rank gluing](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb), [binary square gauge tariff](https://github.com/eliottcassidy2000/math/commit/f7da44ec063591e07fd4daa136bf3f04d25c23cb), [signed list Gram permanent](https://github.com/eliottcassidy2000/math/commit/aba3531ae1a72aa7cee67d0356119a26dd370109). Shannon's anisotropic staircase says to retain the actual budget; here the total number of ones is the independent marked volume. At p=5, the 8-by-8 matrix already covers all compatible residues in the finite census, but the sharp uniform central-volume bound is 10. This distinguishes physical tiling scale and chosen height.
