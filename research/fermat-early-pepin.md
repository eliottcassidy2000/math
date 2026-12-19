# The exact residue n squarings before Pépin's endpoint

**PROVED.** Let \(n\ge2\), and put
\[
 k=2^n,\quad P=F_n=2^k+1,\quad M=2k,\quad D=k-n-1,\quad
 x_t=3^{2^t}\bmod P.
\]
Take \(a_n\) in \([0,M)\) given by
\[
 a_n\equiv-\frac{3^{k/2}-1}{M}\pmod M .
\]
The division is exact and \(a_n\) is odd. We have
\[
 \boxed{ F_n\text{ is prime}\quad\Longleftrightarrow\quad
                x_D=2^{a_n}\pmod{F_n}. }                       \tag{1}
\]
The standard [Pépin test, Theorem 3.1](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)
asks for \(x_{k-1}=-1\). Equation (1) fixes the **particular**
one of the \(k\) possible predecessors among powers of two,
\(n\) squarings earlier.
Only \(3^{k/2}\bmod M^2\) is needed to obtain the target.
The number of large squarings is still exponential in \(n\).
No priority claim is made.

For example the prediction at \(n=33\) is
\[
   x_{8\,589\,934\,558}=2^{5\,223\,695\,811}\pmod{F_{33}} .
\]
Only the right-hand exponent was computed here. The equality
is **OPEN**. So is its uniform failure for all \(n\ge5\).

## 1. The two scales of the same sequence

In the [Fermat-line calculation](../05-knowledge/results/fermat_landing_points_pepin_20261026.md)
the odd Collatz orbit starting at \(F_j\) lands at
\(L_j=(3^{2^{j-1}}+1)/2\) after \(2^{j-1}\) odd steps for \(j\ge2\).
The endpoint test uses \(L_{2^n}\). The target in (1) uses **\(L_n\)**
itself. Put \(A_n=-(L_n-1)/2^n\) as a signed integer. Then
\[
 A_2=-1,\qquad A_{n+1}=A_n-2^n A_n^2,\qquad
 a_{n+1}\equiv a_n+2^n\pmod{2^{n+1}} .                         \tag{2}
\]
These follow by squaring \(1-2^{n+1}A_n\). This proves integrality,
oddness and \(a_n\equiv3\bmod4\). The small calculation does not
evaluate \(x_D\).

If the congruence of (1) holds even modulo a prime \(l\mid P\),
raise it to \(k\). Since \(2^k=-1\) and \(a_n\) is odd,
\(3^{(P-1)/2}=-1\bmod l\). The order of 3 is then \(P-1\),
a power of two, so \(l\ge P\). In particular for a composite \(P\)
the predicted congruence fails at **every** prime component.

For the positive cases, \(F_0=3\) and \(F_1=5\) are prime.
At \(n=2,3,4\) the triples \((D,a_n,x_D)\) are respectively
\((1,7,9),(4,11,249),(11,19,65529)\), each with \(x_D=-8\bmod P\).
They satisfy (1), proving primality by the preceding argument.
At \(n=5\) the target is again \(-8\), but \(x_D=3422723814\)
modulo \(4294967297\).

The rest of the proof establishes necessity. The case \(n=2\)
is \(3^2=2^7\bmod17\). The lower endpoint is real, since the
formula for \(A_n\) does not give an integer at \(n=1\).

## 2. Recovering the orientation of the character

Assume \(n\ge3\) and \(P\) prime. Set \(r=n+1,\ e=M/2=k\).
Take a primitive \(M\)-th root \(\zeta\) and a primitive \(P\)-th
root \(\xi\) in characteristic zero. The reduction
\(\zeta\mapsto2\bmod P\) is legal since 2 has order \(M\) modulo
\(P\). Let \(\chi\) be the order-\(M\) character defined by
\[
        \chi(t)\mapsto t^{(P-1)/M}
\]
under this reduction, with characters extended by zero at zero.
Here \(\chi(-1)=1\) and \(\chi(2)=1\) since \(k\ge2(n+1)\).
Define
\[
  g(\psi)=\sum_{t\bmod P}\psi(t)\xi^t,\qquad
  J(\psi,\rho)=\sum_{t\bmod P}\psi(t)\rho(1-t).
\]
For nontrivial characters with nontrivial product,
\(g(\psi)g(\rho)=J(\psi,\rho)g(\psi\rho)\), and
\(g(\psi)g(\bar\psi)=\psi(-1)P\). Both follow by collecting
the coefficient at each sum of two exponents, as detailed in the
[order-eight calculation](fermat-octic-residues.md).
Every conjugate of such a Jacobi sum has absolute value \(\sqrt P\).

Write \(g=g(\chi)\), and let \(\sigma\) fix \(\xi\) and send
\(\zeta\) to \(\zeta^3\). We will show
\[
 H:=\frac{g^3}{\sigma g}=J(\chi,\chi)J(\chi^2,\chi)
     =\prod_{\substack{1\le j<M\\j\ {\rm odd}}}
       (1-2\zeta^{-j^{-1}})^{\,2-\lfloor 3j/M\rfloor}.          \tag{3}
\]
Inverses in exponents are modulo the order of the root of unity.
The sign in (3) matters. An unknown sign loses the top bit of \(a_n\).

### Factorization up to a root of unity

The elements \(\pi_j=1-2\zeta^{-j^{-1}}\) have norm
\(1+2^e=P\) by the cyclotomic polynomial \(X^e+1\).
Each vanishes at just the evaluation \(\zeta\mapsto2^j\bmod P\).
They account for all primes above \(P\), each with multiplicity
one, since their product is \(P\).

At this evaluation \(J(\chi^a,\chi^b)\) vanishes if and only if
\([aj]_M+[bj]_M<M\), with brackets denoting least nonnegative
residues, provided the characters and product are nontrivial.
Indeed the reduction is the sum of
\(t^u(1-t)^v\) with \(u=[aj]_M(P-1)/M,\ v=[bj]_M(P-1)/M\).
Only degree \(P-1\) can contribute. When present its coefficient
is a signed binomial with upper index below \(P\), hence nonzero.
Each vanishing is simple since \(J\bar J=P\).
For the two sums in (3) the total count is
\[
 \mathbf1_{\{2j<M\}}+\mathbf1_{\{[2j]_M+j<M\}}=2-\lfloor3j/M\rfloor ,
\]
where the two terms are indicators. Thus their product
differs from the proposed product by a unit with all conjugates
of absolute value one. Here opposite exponents add to two, so
the product times its complex conjugate is \(P^2\).
Such a unit is a root of unity by finiteness of the possible
minimal polynomials of its powers. In \(\mathbb Q(\zeta)\)
these roots are precisely \(\mu_M\), by the cyclotomic degree
formula.

### A formula for the full power of the Gauss sum

For \(2\le j\le r\) set \(m_j=2^j,\ \zeta_j=\zeta^{M/m_j}\),
\(C_j=2^{M/m_j},\ \chi_j=\chi^{M/m_j}\), and
\[
    U_j=\prod_{\substack{0<a<m_j/2\\a\ {\rm odd}}}
           (1-C_j\zeta_j^{-a^{-1}}).
\]
The same argument with \(C_j^{m_j/2}+1=P\) shows
\(J(\chi_j,\chi_j)/U_j\in\mu_{m_j}\). In fact it is a sign.
For \(j\ge3\), write \(\psi=\chi_j,\ \phi=\psi^{m_j/2}\).
Counting the preimages of \(4t(1-t)\) gives
\(J(\psi,\psi)=J(\psi,\phi)\) since \(\psi(4)=1\).
Substitute \(t\mapsto t/(t-1)\) in the latter sum to get
\(J(\psi,\phi\bar\psi)\). Symmetry of this last expression shows
that the automorphism of exponent \(m_j/2-1\) fixes it.
That involution preserves the lower odd half of the indices in
\(U_j\), so fixes the quotient. On \(\mu_{m_j}\) only the two
signs are fixed. At \(j=2\) the term \(t=1/2\) contributes 1
and all other terms pair under \(t\mapsto1-t\), so the sum is
1 modulo 2 in the Gaussian integers. The same holds for \(U_2\),
ruling out both imaginary units.

Squaring the Gauss sums recursively and using \(g(\phi)^2=P\)
for the quadratic character gives
\[
                  G=g^M=P\prod_{j=2}^r U_j^{2^{j-1}} .          \tag{4}
\]
Every sign has disappeared.

## 3. Fixing the last sign at 2

Work at a place above 2 normalized by \(v(2)=1\). Put
\(\lambda=1-\zeta\), so \(v(\lambda)=1/e\), by the Eisenstein
polynomial \((1-X)^e+1\). Define
\[
       W=1+\lambda^{e-2}+\lambda^{e-1}.
\]
We claim
\[
 G\equiv W^M\equiv
  1+2^r(\lambda^{e-4}+\lambda^{e-1})\pmod{2^{r+1}}.            \tag{5}
\]
Here and below a modulus \(2^b\) means valuation at least \(b\).

For the last two levels of (4) let \(S_j\) be the sum of the
\(\zeta_j^{-a^{-1}}\) appearing in the factors. Modulo 2 their
exponents run through the odd classes modulo \(m_j/2\) once.
The geometric sum in characteristic two gives
\[
 S_r\equiv(1+\lambda)\lambda^{e-2},\qquad
 S_{r-1}\equiv(1+\lambda^2)\lambda^{e-4}\pmod2 .
\]
For example the first sum is
\(\zeta(1+\zeta^2+\cdots+\zeta^{e-2})\).
The valuations are \(1-2/e,1-4/e\).
Thus \(U_r=1-2S_r+O(4)\) and \(U_{r-1}=1-4S_{r-1}+O(16)\),
where \(O(2^b)\) denotes divisibility by \(2^b\).
In (4) only the two linear contributions \(-2^r S_r,-2^r S_{r-1}\)
survive modulo \(2^{r+1}\).
Indeed \(v_2\binom{2^a}{b}=a-v_2(b)\) for \(1\le b\le2^a\),
by the odd coefficients in row \(2^a-1\) modulo two.
For \(b\ge2\) the valuations at the top two levels are at least
\(r-1-v_2(b)+b(2-2/e)\) and \(r-2-v_2(b)+b(3-4/e)\),
respectively, both at least \(r+1\).
For \(j\le r-2\) even the linear bound is
\(j-1+2^{r-j}\ge r+1\), and \(P\equiv1\bmod2^{r+1}\).
This proves the claim for \(G\).

For \(y=W-1\), the terms of degree \(b\ge3\) in \(W^M\) have
valuation at least \(r-v_2(b)+3b/4\ge r+1\).
Consequently \((W^M-1)/2^r\equiv y+y^2/2\bmod2\).
Since \((1-\lambda)^e=-1\), the same binomial valuations give
\(\lambda^e/2\equiv1\bmod\lambda^{e/2}\). Thus
\(y^2/2\equiv\lambda^{e-4}+\lambda^{e-2}\bmod2\), using
\(e-4+e/2\ge e\). This proves (5), including the endpoint \(e=8\).

Choose \(\eta\in\mu_M\) maximizing \(v(g/W-\eta)\).
For every other root \(\alpha\), ultrametricity gives
\(v(g/W-\alpha)\le v(\eta-\alpha)\).
The valuations on the right sum to \(r\) by differentiating \(X^M-1\)
at \(\eta\). Thus (5) implies
\[
                        g=\eta W+2u,\qquad v(u)\ge0 .
\]
The automorphism \(\sigma\) preserves the place and acts trivially
on the residue field. Indeed the odd-order roots of unity give an
unramified extension at 2 by lifting the distinct roots in a finite
residue field, and adjoining \(\zeta\) is totally ramified by the
same Eisenstein polynomial. The first extension is fixed.

We have \(W^3\equiv \sigma W\) to valuation **strictly above one**.
To see this, \(W^3-W\) already has this valuation, and
\(\sigma\lambda=3\lambda-3\lambda^2+\lambda^3\).
In expanding \(\sigma(\lambda^{e-2}+\lambda^{e-1})\) through
degree \(e\), coefficients in these degrees can be read modulo
two since they multiply positive powers of \(\lambda\).
The degree \(e-1\) correction is even. The two corrections
in degree \(e\) have coefficients
\((e-2)+\binom{e-2}{2}\) and \(e-1\) modulo two, both odd,
and cancel. Hence \(v(g^3-\sigma g)>1\) since
\(\sigma\eta=\eta^3\) and \(3(\eta W)^2u-\sigma u\) reduces to zero.
It follows that \(v(H-1)>1\). The proposed product in (3) also
differs from one by valuation above one. Its linear coefficient
after extracting 2 reduces to the sum of its exponents, \(M/2\),
which is even. Every nonidentity element of \(\mu_M\) differs from
one by valuation at most one. The unit in (3) is therefore **one**.

## 4. Reduction at 3 and the Collatz quotient

Reduce at any prime above 3. Frobenius and the substitution
\(t\mapsto3t\) give \(g^3=\chi(3)^{-3}g(\chi^3)\) there.
The denominator in \(H\) is a unit there since \(3\nmid P\).
Write \(u_j=1+\zeta^{-j^{-1}}\) for the reduction of \(\pi_j\).
All are nonzero. Take
\[
             R=\{1\le j<M:j\equiv1,3\bmod8\}.
\]
This is a set of representatives of the odd classes up to sign,
permuted by multiplication by 3. Write \(f_j=\lfloor3j/M\rfloor\).
The two factors with indices \(j,-j\) in (3) have product
\[
              u_j^{2-f_j}u_{-j}^{f_j}
                       =u_j^2\zeta^{j^{-1}f_j}.
\]
But \(u_j^3=u_{j/3}\) with indices modulo \(M\), so
\(\prod_{j\in R}u_j^2=1\). Thus
\[
                  \chi(3)^{-3}=\zeta^{\sum_{j\in R}j^{-1}f_j}.
\]
The equality lifts to characteristic zero since distinct \(M\)-th
roots remain distinct in odd characteristic.

Now \(b_j=3j-Mf_j\) permutes \(R\). Multiplying the ratios gives
\[
 3^{M/4}=\prod_{j\in R}\frac{3j}{b_j}
       \equiv1+M\sum_{j\in R}f_j b_j^{-1}\pmod{M^2}.
\]
Since \(3b_j^{-1}\equiv j^{-1}\bmod M\), the exponent above
equals \(-3a_n\bmod M\). Cubing permutes \(\mu_M\), hence
\(\chi(3)=\zeta^{a_n}\). Reducing at \(\zeta\mapsto2\) proves (1).

## 5. All orbit intersections, including the Collatz branch

**PROVED.** For composite \(P\), any unit \(u\) with Jacobi symbol
\((u/P)=-1\) satisfies
\[
                        \langle u\rangle\cap\langle 2\rangle=\{1\}.
                                                                    \tag{6}
\]
Indeed a nontrivial intersection contains \(-1\), the unique
involution of \(\langle2\rangle\). Suppose \(u^j=-1\bmod P\) with
\(j>0\), and write \(h=1+v_2(j)\). For every prime \(l\mid P\)
the local order of \(u\) has 2-part exactly \(2^h\).
Thus \(l\equiv1\bmod2^h\), and \(u\) is a nonsquare modulo \(l\)
exactly when \(l\equiv1+2^h\bmod2^{h+1}\), by cyclicity.
The Jacobi sign requires an odd number of the latter primes,
counting multiplicity. Multiplication forces
\(P\equiv1+2^h\bmod2^{h+1}\), so \(h=k\). Then \(l\ge P\),
a contradiction. This argument uses global parity across the
prime components. Each single component admits the half-turn
if its local order is even.

Both 3 and \(3/4\) have Jacobi sign \(-1\) since \(P\equiv5\bmod12\).
Consequently the affine permutation \(x\mapsto(3x+1)/4\bmod P\)
puts 0 and 2 on different cycles at **every** composite Fermat
number in scope. Translation by 1 identifies the question with
whether \(-1\) is a power of \(3/4\). This extends the composite
examples in [THM-4800, valuation-two half-turn](../01-canon/theorems/THM-4800-pepin-as-the-valuation-two-collatz-branch-trivial-cycle-half-turn-fermat-line-arc-mersenne-mirror.md).
At a prime the two points share a cycle, since a nonsquare generates
the entire multiplicative group of power-of-two order.

At a prime there is a complete schedule. For \(j\) any integer,
\[
   3^j=2^b\bmod P
   \quad\Longleftrightarrow\quad
   2^D\mid j,\qquad b\equiv a_n(j/2^D)\pmod M.                 \tag{7}
\]
Indeed 3 has order \(2^k\) and 2 has order \(M\), so the
subgroup of powers of 2 consists precisely of the powers of
\(3^{2^D}\). Equation (1) fixes their orientation.
For \(u=2^c3\) replace \(b\) by \(b-cj\) in (7).
If \(n\ge3\), \(D\ge n+1\), so the adjustment is zero on these
dates. In particular the same schedule works for \(3/4\).
For the squaring sequence \(x_t\), nonidentity powers of two
occur exactly at \(D\le t<k\) in the prime case, and never in
the composite case. Equation (6) makes no assertion about a
return to 1.

## 6. A necessary collapse in signed binary weight

Define \(w(z)\) as the minimum number of terms in a signed sum
of powers of two representing \(z\bmod P\). Positions are arbitrary
integers since \(2^k=-1\). Suppose \(P\) is prime and \(n\ge3\).
Then \(w(x_D)=1\) and \(w(x_{D-1})=2\). In fact for \(B=2^{k/4}\)
one has \((B-B^3)^2=2\bmod P\), so
\[
 x_{D-1}=\pm 2^{(a_n-1)/2}(B-B^3)\pmod P.
\]
Equation (7) excludes a single term.

There is also a growing lower bound just before this pair.
Let \(2\le h\le D\), \(t=2^{h-1}\), and \(w=w(x_{D-h})\).
Use the explicit carry budget \(\mathcal B(s,T)\) denoted by
\(B(s,T)\) in [the sparse torsion proof](fermat-sparse-torsion.md).
Then
\[
 \boxed{\frac k2\le t^{w-1}\mathcal B(w+1,w^t+2).}             \tag{8}
\]
For fixed \(h\) this requires
\(w\ge n/(h-1)-O_h(\log n)\).
For every possible prime with \(n\ge33\), reading forward, the
required weights are at least
\[
 \begin{array}{c|rrrrrrrrr}
 h&8&7&6&5&4&3&2&1&0\\\hline
 w(x_{D-h})&5&5&6&7&10&14&27&2&1 .
 \end{array}
\]
The final two entries are exact. These bounds at each time do
not assert monotonicity of the actual weights.

**Proof of (8).** Write \(z=x_{D-h}\) as a minimal signed sum,
\(i=2^{k/2}\), and \(L=k/2\). The two-term expression above is
a power of two times \(1+i\), since \(1-i=-i(1+i)\).
Thus for an integer \(b\),
\[
                         z^t=2^b(1+i)\bmod P.
\]
Here \(w\ge2\) by (7). We detail the changes to the
[characteristic-zero lifting argument](fermat-sparse-torsion.md#recording-the-carries)
because the monomial on the right has its own free exponent.

Expand this congruence into \(T=w^t+2\) leaves. There are \(w\)
variables for the positions of \(z\) and one variable for \(b\).
A leaf on the left has exponent vector of coordinate sum \(t\)
in the first \(w\) variables. On the right the vector is the
last unit vector, with extra shift 0 or \(L\).
Compare equal exponent residues modulo \(2L\), cancel opposite
terms, and for equal terms take the lower carry height and
increment it. As in that proof, distinct residues cannot sum
to zero, and potential \(2^{\rm height}\) gives the comparison
system
\[
         A a=K L+\delta,\qquad
         \sum_j(2^{|\delta_j|}-1)\le T-2 ,
\]
where \(a\) lists the positions including \(b\). The last column
of \(A\) is \(-1/t\) times the sum of the others. Let \(\rho\le w\)
be its rank. Use a column basis among the first \(w\) columns.
Every corresponding \(\rho\)-minor has magnitude at most \(t^\rho\)
by the difference-row argument, allowing the zero vector on the
right. When \(\rho=w\), all are divisible by \(t\) by column summation.

If (8) fails, adjoining \(K\) to this basis does not increase
the rank. Indeed every augmented minor of size \(\rho+1\) is
bounded by \(t^\rho\mathcal B(w+1,T)/L\), replacing \(K\) by
\(-\delta/L\) and expanding. This is below 1 if \(\rho<w\),
and below \(t\) with divisibility by \(t\) if \(\rho=w\).
Choose a nonzero basis minor of absolute value \(d\) (1 for
rank zero), so \(Au=dK\) has an integral solution.
The 2-part of \(d\) divides \(L\), since
\(\mathcal B(w+1,T)\ge t\) by \(w^t\ge2^t\), whence
\(L>t^w\ge d\).

Write \(L=d\ell+c,\ 0\le c<d\). As in the cited lift,
replace \(i\) by a complex square root \(\eta\) of \(-1\)
and \(2^{a_j}\) by \(2^{a_j-\ell u_j}\alpha^{u_j}\),
where \(\alpha^d=\eta 2^{-c}\) is chosen in a dyadic cyclotomic
field extended by \(2^{1/d_{\rm odd}}\).
Here \(d_{\rm odd}\) is the odd part of \(d\).
All comparison ratios are preserved. This gives
\(\widetilde z^t=2^{b-\ell u_{w+1}}\alpha^{u_{w+1}}(1+\eta)\).
We may and do take \(u_{w+1}=0\) since the chosen basis excludes
the final column. The right hand side is \(2^b(1+\eta)\).
As \(t\) is even, this would put a square root of \(2^b(1+\eta)\)
in the field. After adjoining sixteenth roots of unity this would
give \(2^{(2b+1)/4}\), and hence \(2^{1/4}\) by Bézout.
But the cyclotomic part contains \(\sqrt2\) and omits \(2^{1/4}\)
by abelianity, and the remaining extension has odd degree.
This contradiction proves (8).

The same digit-counting issue appears for witnesses to the
opposite conclusion. See the concurrent [second orientation estimate](gauss-fermat-second-orientation-signed-digit-fence.md)
and [moving exponent bounds for both products and sums of squares](fermat-sparse-identities.md).
Here the obstruction applies to a required state in a specific
orbit at a hypothetical prime.

## 7. What remains

The two sides of the test have different information. The small
integer \(a_n\) can be computed at every index without knowing the
status of \(F_n\). It fixes one of the roots of \(-1\), while the
actual trajectory depends on the whole modulus. As a control,
\(2^{a_n}\) always squares down to \(-1\) after \(n\) steps,
even at composites. Checking that endpoint starting from the
prediction would give a tautology.

**OPEN.** A uniform proof that \(x_D\) avoids the single target
in (1) for \(n\ge5\) would prove exactly five. For example it
would suffice to rule out the signed-weight drop in §6 at the
specified times for the actual orbit from 3 beyond the verified
range. The lower bound alone cannot do that. A prime field of
the given size would admit the algebraic roots, and nothing
above stops a large signed sum from squaring to a short one.
The parity argument (6) assumes compositeness and cannot be used
to infer it. The known range \(5\le n\le32\) is reported in
[*Introduction to Number Theory*, p. 178](https://files.wolframcdn.com/pub/ebooks/IntroductionToNumberTheory/NumberTheory-Final-02-20260728.pdf#page=188).

## 8. Finite checks

Run the [checker](../04-computation/experiments/fermat_early_pepin.py)
with the [carry budget code](../04-computation/experiments/fermat_sparse_torsion.py)
in the same directory, using Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_early_pepin.py
    python3 -OB 04-computation/experiments/fermat_early_pepin.py

**FINITE-EXACT.** The orbit comparison uses \(2\le n\le14\).
At \(n=3,4\) the checker also multiplies the two defining Jacobi
sums and compares them to the integral product in (3).
For \(3\le n\le8\) it checks (5) and the reduction of the
product in (3) modulo 3 independently of any primality assumption.
For \(2\le n\le15\) it compares the sum over \(R\) to the closed
quotient, and through \(n=500\) it checks the bit recurrence (2).
None of these calculations treats an unknown \(F_n\) as a prime.

Standard output in both modes has SHA-256
`899e04a6432af650e891fe42b255f1d41de28a5c4a8e691c0f41e9c0c766cbc0`.

    orbit 2 depth 1 a 7 match True
    orbit 3 depth 4 a 11 match True
    orbit 4 depth 11 a 19 match True
    orbit 5 depth 26 a 35 match False
    orbit 6 depth 57 a 3 match False
    orbit 7 depth 120 a 67 match False
    orbit 8 depth 247 a 195 match False
    orbit 9 depth 502 a 963 match False
    orbit 10 depth 1013 a 451 match False
    orbit 11 depth 2036 a 3523 match False
    orbit 12 depth 4083 a 5571 match False
    orbit 13 depth 8178 a 9667 match False
    orbit 14 depth 16369 a 1475 match False
    cyclotomic identities 3 direct Jacobi comparison True
    cyclotomic identities 4 direct Jacobi comparison True
    cyclotomic identities 5 direct Jacobi comparison False
    cyclotomic identities 6 direct Jacobi comparison False
    cyclotomic identities 7 direct Jacobi comparison False
    cyclotomic identities 8 direct Jacobi comparison False
    F_33 target exponent only 5223695811
    conditional signed weights, h=2..8, n>=33 [27, 14, 10, 7, 6, 5, 5]
