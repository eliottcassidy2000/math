# Singer Frobenius banks: exact high-reliability puncturing via AntiGriesmer

The [degree-seven Fano packet](https://github.com/eliottcassidy2000/math/commit/8df56f561905fe0a29747d7bcc5352d4e4eb0c07) is the first binary projective member of a general family. The finite-code inequality below is the AntiGriesmer bound, not a new coding-theory claim; see [Chen and Xie, Projective linear codes and their simplex complementary codes](https://doi.org/10.1016/j.jalgebra.2025.02.026). The application here identifies exactly what complementary point set gets removed in a Frobenius bank.

For prime power q and rank r>=2, set E=q^r−1, n=E/(q−1). Take a primitive degree-r polynomial f(T) over F_q, and let F be q-Frobenius on K=F_(q^E). The coefficient space U=ker f(F) has dimension r over F_q: its associated degree-q^r linearized polynomial is separable and divides X^(q^E)−X by composition. In the basis of the first r consecutive Moore rows, all further rows obey the recurrence f and have coordinates of T^i mod f. The first n exponents therefore give one representative of each projective point of PG(r−1,q): multiplying by T cycles the nonzero elements of F_(q^r), and its projective order is n. Use distinct positions among these n public phases. In the binary case n=E, so this uses the entire exponent bank.

Every nonzero functional is nonzero on exactly q^(r−1) bank points. To survive t erased positions let g=q^(r−1)−t−1. A point set D can be omitted iff every functional is nonzero on at most g points of D. In particular g<0 is impossible, and for g>=0
```
|D| ≤ g + floor(g/q) + floor(g/q²) + ... .
```
Proof: pick a functional u attaining the maximum h<=g on D and put D0=D∩ker u. For any functional x sum the D-weights of x+λu over λ∈F_q. Outside the kernel each point contributes q−1; inside it contributes q when x is nonzero there. The sum is at most qh, implying that x has D0-weight at most floor(h/q). Iterate on the residual set. This is the anticode version of passing to the other side of a cut.

The bound is attainable if r>=Σ_j c_j(j+1), where g=Σ_j c_j q^j. Omit c_j projective j-spaces on independent vector subspaces. Their sizes add to the bound, and each has functional weight at most q^j. This dimension condition is sufficient, not asserted necessary. For binary q the exact saving in this range is 2g−popcount(g). In particular residual slack g=0,1,2,3 buys 0,1,3,4 omitted positions (using enough ambient rank). In the Fano example t=2 gives g=1 and exactly one omission out of seven, recovering the six-read optimum.

Contrast the [two-shore rectangular seam punctures](https://github.com/eliottcassidy2000/math/commit/2f4b15f456b51bfc042b34ffe1c11079ed19fa45): there a weakest single-arc cut forces nonoverlap of omitted rectangles, whereas here the omission count comes from residual hyperplane loads. The Singer construction is an explicit local coefficient packet, not a description of the extracted Lean auxiliary nor a global integral lift.
