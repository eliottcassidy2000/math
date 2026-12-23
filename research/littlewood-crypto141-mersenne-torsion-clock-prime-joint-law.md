# Joint torsion clock law: named primes versus independent Haar charts

Ordered session 182/223, directory 000141 (manifest scope only). Independent mathematical extension of 140, with no claim about the directory's algorithm.

Let m=h+3 and n_h=2^m−1 be the size of the dyadically doubled DRT from order 7. For each odd prime p let d_p=ord_p(2), a_p=v_p(2^{d_p}−1). At all positive heights the p-primary Smith rectangle has width r=n_{h−1}−1 and depth E_p(m)=v_p(2^m−1). The rung-normalized mass equals E_p.

**Exact finite joint law.** For a finite set P of distinct odd primes and thresholds t_p≥1, the natural density of rungs simultaneously having E_p≥t_p is 1/L, where
L=lcm_{p∈P}[d_p p^{max(0,t_p−a_p)}].
Indeed the elementary lifting-exponent formula gives E_p=0 if d_p∤m and a_p+v_p(m) otherwise (p∤d_p). Each threshold is thus exactly a divisibility condition. The finite count in 1≤m≤X is floor(X/L), not only an asymptotic. Restricting m≥4 removes finitely many rungs.

Condition on every prime in P being present, which means D=lcm d_p divides m. Then
E_p=a_p+v_p(D)+Z_p,
where the Z_p are independent geometric variables with Pr(Z_p≥k)=p^{−k}, k≥0. To prove this write m=Dj; conditional natural density on multiples of D reduces to uniform density of j, and CRT makes the prime-power conditions independent. Consequently the joint excess distribution is an exact product, but only after the common clock baseline has been paid. The unconditioned presence indicators have covariance (gcd(d_p,d_q)−1)/(d_p d_q)≥0. Pairwise independence iff their orders are coprime; all presence indicators are independent iff all orders are pairwise coprime.

**A six-prime concrete seam.** d_3=2,d_5=4,d_7=3,d_13=12,d_19=18,d_31=5. Their common D=180=2²·3²·5. Since every base valuation a_p=1, a common hit forces E_3≥3, E_5≥2, and E_7,E_13,E_19,E_31≥1. Density 1/180 versus product 1/(2·4·3·12·18·5)=1/25920, exactly 144 times larger. A further mark 127 has d=7 and introduces a genuinely new independent presence clock; it also shifts the existing E_7 baseline by one. Independence of mark occurrence therefore need not imply independence of the marked heights.

This is a precise finite-stage dictionary among prior 144/1440 calibration, signed modular multiplication-table overlaps (CRT meets), and normalized doubled Smith/Ferrers torsion. It explains an arithmetic alias between prime-local reductions before one assigns any independent Haar law, and is not a proof of uniform independence of prime signs or the absolute shtuka.