# The leading Tor constant factors exactly into the two generator defects

The [universal growth law](./fermat_toric_artin_universal_tor_growth_rate_20261211.md) identifies the exponential base of the cyclic quotient surface. Euler and Parmenides observed that a common hub gives rank-one normalized convergence. The prefactor is explicit: one special partner, weight one, counts **one missing monomial per adjacent generator step**. This calibrates the stationary average without ever solving for the stationary distribution.

Work in the split tame cyclic quotient \(R=k[[u,v]]^{\mu_d}\) of type \(1/d(1,q)\), with algebraically closed \(k\), \(1\le q<d\), \((q,d)=1\); use weight modules \(M_a\). Put \(r_a=\mu(M_a)-1\) and \(K=e(R)-1\). For any nonzero weight \(a\),
\[
 \operatorname{length}T(M_a,M_1)=r_a,\qquad
 \operatorname{length}\operatorname{Tor}_i^R(M_a,M_1)=r_a K^i
 \quad(i\ge1).                                               \tag{1}
\]
Here \(T\) is the kernel of ordinary multiplication. For every non-A quotient, so \(K\ge2\), and every pair of nonzero weights \(a,b\),
\[
 \lim_{i\to\infty}\frac{\operatorname{length}\operatorname{Tor}_i^R(M_a,M_b)}{K^i}=r_a r_b. \tag{2}
\]
The convergence is geometric for a fixed quotient. More quantitatively the two-step hub mass is at least \((K-1)/K^2\), and this uniform bound for the designated hub is sharp. For A-type quotients \(K=1\), the mixed-weight formula remains the minimum of the four distances, and need not equal \(r_a r_b\).

## Calibration by the pure axes

Write \(c=d-r\) for a successor across an adjacent staircase gap of horizontal size \(r\). The gap arises by scanning \(qj\bmod d\) until the first positive residue at most the preceding horizontal coordinate; let \(h\) be that first index. Equivalently \(qh\equiv r\pmod d\). As the residue 1 always qualifies, \(h\le u_0\), where \(u_0\) is the inverse of \(q\bmod d\) chosen in \([1,d-1]\). The two generators of \(M_1\) are \(u,v^{u_0}\). The product \(uM_c\) contains *every* target monomial in \(M_{c+1}\) whose exponent of \(u\) is positive. Along the \(v\)-axis, the product \(v^{u_0}M_c\) starts at exponent \(u_0+d-h\), which is at least \(d\) and less than \(2d\). The target pure \(v\)-axis monomials start at the remainder of that exponent modulo \(d\). Hence exactly one monomial is missing.

To relate the cokernel to the tensor kernel, present \(M_a\) using its ordered minimal monomial generators. At any given target bidegree, the eligible generators form an interval, and adjacent differences span all relations freely. For adjacent lcm address \(L\), the full relation module over the free coordinates tensored with \(M_b\) is \(M_{c+b}\) shifted by \(L\), where \(c=d-r\) is the successor weight. Tensoring the original syzygy only accounts for its submodule \(M_cM_b\). Independence of adjacent two-term columns shows the tensor kernel is the direct sum of the corresponding cokernels. This is Euclid's adjacent-kernel decomposition. Applying the pure-axis calculation to \(b=1\), each of the \(r_a\) edges contributes length one, proving the first formula in (1). After \(i\) syzygies there are \(r_a K^{i-1}\) rank-one summands, each Ulrich with \(r_c=K\) by minimal multiplicity. Dimension shifting gives the second formula.

## Refined reset and the limit

Normalize the successor matrix on reached weights to a stochastic matrix \(P\) by dividing each multiplicity by \(K\). Let the hub be \(s=d-q\). Horizontal gaps are obtained by greedy subtraction: for residual coordinate \(x\), take the first positive residue \(qj\bmod d\) that is \(\le x\), subtract it, and repeat on the new residual coordinate. This is the staircase scanning rule starting one step after the previous record. A gap of size \(r\) gives the successor \(d-r\).

If \(q\le s\), every gap is at most \(q\), since \(q\) is the first positive residue and later qualifying first residues are lower records. Every reached state is then \(\ge s\ge q\), so its next row contains a gap \(q\) and hence a direct arrow to \(s\). This gives hub mass at least \(1/K\) in two steps. If \(q>s\), then \(s>1\) outside A-type, and the initial positive residues \(q,q-s,q-2s,\ldots\) descend to a positive remainder less than \(s\). For any initial \(x\), the first selected gap leaves remainder \(<s\): this follows from that list if a gap qualifies there, or from \(x<s\) otherwise. Therefore each of the other \(K-1\) gaps is \(<s\), giving a successor \(>q\) with a direct arrow to \(s\). So in both cases
\[
 P^2(a,s)\ge (K-1)/K^2.
\]
For the family \(d=2K+1,q=K+1\), the first two record residues are \(K+1,1\), and the two states are \(K,2K\). State \(K\) goes \(K\) times to \(2K\); state \(2K\) goes once to \(K\) and \(K-1\) times to \(2K\). From \(2K\) the two-step mass at the designated hub \(K\) is exactly \((K-1)/K^2\).

The uniform common mass gives a contraction of two-step total variation distances by at most \(1-(K-1)/K^2\), by splitting off the shared point mass. There is a unique stationary distribution \(\pi\). For a fixed partner \(b\), dividing the finite weight recurrence by \(r_a K^{i-1}\) yields a Markov average approaching a value \(L_b=\sum_c\pi(c)\operatorname{length}T(M_c,M_b)\) independent of \(a\). Since Tor is symmetric in its two arguments, \(r_aL_b=r_bL_a\). The axis calibration gives \(r_1=1\), \(L_1=K\), hence \(L_b=K r_b\). This is (2). Nemenyi's four-tetrahedral calculation was a cue to look for a single normalization sample rather than approximate a global coefficient numerically.

All claims here concern the algebraic quotient model. The stationary limit does not replace any local connectivity or exhaustion test on the actual analytic Habiro Artin cover.
