# Three-register unipotent wrap: exactly where 2 and 3 change the integral defect

Use [the matrix-wrap power-and-norm presentation](https://github.com/eliottcassidy2000/math/blob/60150c910a99b91f99d6af0414cc51d4428b06f0/research/gauss-koizumi-twisted-cycle-power-and-norm.md). Write a=n/gcd(m,n), d=gcd(m,n), and take H=I+J with one nilpotent Jordan block J of size three and superdiagonal 1. The defect is (d−1) copies of C=coker(H^a−I) plus one of N=coker(1+H+⋯+H^(a−1)).

For a prime p dividing a, write t=v_p(a). The p-primary Smith exponents, including zero exponents as trivial factors, are:
```
                C: one free slot plus        N: three torsion slots
p=2             (t−1, t+1)                  (t−1, t−1, t+2)
p=3             (t, t)                      (t−1, t, t+1)
p≥5             (t, t)                      (t, t, t)
```
No prime outside a contributes torsion. Thus a shear with three identical seam eigenvalues distinguishes precisely the first two small primes, and the factor at 3 is invisible in all power slots: it lives only in the final norm slot.

Proof. The norm matrix is N_3=aI+bJ+cJ², b=binom(a,2), c=binom(a,3). The power minus identity is JN_3, so its nonzero Smith slots are those of N_2=[[a,b],[0,a]]. At 2 the valuations of a,b,c are t,t−1,≥t, interpreting zero coefficients as infinite. In N_3 the entry ideal has valuation t−1, and the ideal of 2×2 minors has minimum valuation 2t−2, attained by b²−ac. The determinant has valuation 3t. At 3 the entries have valuations t,t,t−1, and the same distinguished minor has valuation 2t−1, the minimum; this gives the second row. At any larger dividing prime all entries are divisible by p^t and the normalized diagonal is a unit, giving the third row. N_2 follows from its entry minimum and determinant. Nondividing primes are excluded by the determinants of N_2 and N_3.

More generally for a single Jordan block of size r, at primes p>r dividing a, all coefficients binom(a,j) with 1≤j≤r are divisible by p^t (use binom(a,j)=(a/j)binom(a−1,j−1)); after division the norm has a unit diagonal. Its r slots are all t, and the r−1 power torsion slots are also t. Hence the marked Jordan length gives an exact list of *possible* exceptional primes, unlike the seam eigenvalues alone. This is an integral local-system calculation, not a cryptographic or arithmetic-height application.
