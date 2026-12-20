# What an arbitrary local product can retain in several directions

**PROVED.** A carry rule whose weighted parity is independent of the
choice of flipping height on **one** sufficiently separated prime
control can read only a linear combination of the original height
columns, apart from a constant input. This statement allows arbitrary
degree, several simultaneous directions, and all products among the
sites of the window. The test is local even though the conclusion
holds on other moduli, including cases where the sites coincide.

## The rule and the control

Use \(k=2^n,\ P=2^k+1,\ n\ge3\), \(H=\langle2\rangle\),
\(X=(\mathbb Z/P\setminus\{0\})/H\). As in the
[centered product](fermat-centered-carry-products.md),
\(h(2x)=h(x)+1\), and \(\pi\) sums over \(X\) in characteristic
two. For a tuple of units \(b_1,\ldots,b_r\) set \(a_i=b_i^2\)
and \(a^v=\prod_i a_i^{v_i}\) for \(v\in\mathbb Z^r\).
Let \(A\subset\mathbb Z^r\) be finite and nonempty. Take any
Boolean function \(f((z_v)_{v\in A})\) invariant under simultaneous
complement of all its inputs. Equivalently it is an arbitrary
function of the differences with respect to a chosen site. Thus
it includes products of displacement bits along translated edges
of the window. Its read is
\[
    E_f(s)=\pi\left(w_s(x) f((h(a^v x))_{v\in A})\right)
\]
using the [Nim row](fermat-height-pairing.md#the-measured-entries)
\(w_s=C_s+C_1\). Complement invariance makes the read well defined
on doubling orbits.

Suppose at a particular prime \(F_n\) with a particular tuple \(b\)
that the map \(u\mapsto a^u H\) is injective on \(A-A\), and
\(E_f(3)\) has the same value for every flipping height. Then
there are bits \(u_1,\ldots,u_r\) depending only on the rule such
that for **every** \(F_n\) in the range above, every tuple of units,
every unit \(s\) and every flipping height,
\[
      \boxed{ E_f(s)=f(0)\,\pi(w_s)+\sum_{i=1}^r u_i B(s,b_i). } \tag{1}
\]
The converse holds for such an identity by the
[height formula](fermat-height-pairing.md#the-measured-entries).

An explicit control is available for a box
\(A\subseteq\prod_i\{0,\ldots,d_i\}\) whenever
\(\prod_i(2d_i+1)\le L=(P-1)/(4k)\). Choose
\(b_i=3^{m_i}\) with \(m_i=\prod_{j<i}(2d_j+1)\). Indeed 3
generates the units at a prime, so 9 has order \(L\) modulo
\(H\), and the difference box maps injectively by mixed radix.
In particular \(F_4\) with \(L=1024\) and
\(b=(3,3^{31})\) tests any rule on a \(16\) by \(16\) window.
The hypothesis demands independence over all heights at this one
control. No extrapolation from the value at the actual popcount
height is used.

## One flipped orbit forces cancellation of all translates

At the prime control \(w_3=Y^2+Y^4\,1_{U^2}\), where
\(U=(\mathbb Z/P)^\times\). Work on the coefficient of \(Y^4\).
Flip \(h\) on one whole doubling orbit in \(U^2\), with
representative \(x\). Exactly the windows based at \(a^{-v}x\),
\(v\in A\), can change. In each window only input \(v\)
changes. As representatives for the affected sites take
\(a^{w-v}x\), \(v,w\in A\). Injectivity on \(A-A\) makes their
heights independent variables indexed by the differences \(w-v\).
Taking different representatives for the window bases could only
complement all inputs together. We have the polynomial identity
\[
  0=\sum_{v\in A}(\partial_v f)((z_{w-v})_{w\in A}),
\]
where the Boolean derivative is the XOR of the two values at input
\(v=0,1\), leaving the other variables free.

Write \(c_D\) for the coefficient of the squarefree monomial
with support \(D\subseteq A\) in \(f\). For each nonempty
translated shape \(S\) containing the origin, the coefficient
of the monomial supported on \(S\setminus\{0\}\) in the
derivative sum is
\[
                        \sum_{v:\ S+v\subseteq A} c_{S+v}.
\]
Therefore every nonempty shape occurs an even number of times.
Pair the monomials of each shape arbitrarily. Writing \(T_d\)
for translation of all indices by \(d\), this gives
\[
  f=f(0)+\sum_j (1+T_{d_j})M_j,\qquad
                 u=\sum_j d_j\bmod2,                           \tag{2}
\]
where \(M_j\) are nonempty monomials and the \(d_j\) are integer
vectors. Modulo two, the sum of the paired displacements is
independent of the pairing and its orientation.

A caution is needed here. The individual monomials in (2) may
depend on the choice of doubling representative. Telescoping each
pair directly on \(X\) could lose a bit. The remaining step
computes it exactly.

## Reducing a finite orbit to a twisted cycle

Work at any target modulus and tuple, on one orbit of the action
of \(\mathbb Z^r\) on \(X\) by the \(a_i\). Let \(x\) represent
its base point, and let \(\Lambda\) be the stabilizer lattice.
The lifted height \(g(v)=h(a^v x)\) obeys
\[
             g(v+\lambda)=g(v)+\epsilon(\lambda)
                   \qquad(\lambda\in\Lambda).
\]
Indeed \(a^\lambda x=2^j x\), giving the homomorphism
\(\epsilon(\lambda)=j\bmod2\). Any two heights on the lattice
with this twist differ by a function on \(\mathbb Z^r/\Lambda\).
Their orbit sums of \(f\) agree, even when window sites coincide.
In fact replace \(\Lambda\) by \(m\Lambda\) for a sufficiently
large odd \(m\) so the differences in \(A-A\) become distinct.
The two lifted arrays still have the same twist on this sublattice.
On the enlarged quotient one can change one site at a time by
flipping all its lattice translates together. The derivative
identity above makes the change of the sum zero at each flip.
Each original sum has been repeated \(m^r\) times by complement
invariance, preserving its parity. This proves agreement on the
original quotient.

Choose a rational functional on \(\mathbb Z^r\) taking integral
values on \(\Lambda\) and reducing there to \(\epsilon\) modulo
two. Assign the desired values zero or one to a lattice basis
and extend linearly. Write the functional as \(v\mapsto p\cdot v/M\)
with integral \(p\), positive \(M\) and
\(\gcd(p_1,\ldots,p_r,M)=1\). We may thus use the special height
\[
                 g(v)=\lfloor p\cdot v/M\rfloor\bmod2 .
\]
The map \(v\mapsto p\cdot v\bmod M\) is onto the cycle of
length \(M\) with equal fibers, each of size \(R\), say.
Hence the orbit sum is \(R\) times the sum on that cycle of
the rule obtained by replacing every index \(v\) by the scalar
\(p\cdot v\). Its input is the antiperiodic word
\(q(j)=\lfloor j/M\rfloor\bmod2\), with \(q(j+M)=q(j)+1\).

On the integer line let \(T\) shift indices by one. After this
replacement, (2) becomes \(f_p=f(0)+(1+T)G\). Each translated
pair contributes to \(G\) the sum of \(|p\cdot d_j|\)
consecutive translates of its monomial by telescoping, with a
backward shift when \(p\cdot d_j<0\). Since \(f_p\) is complement
invariant, \(G(q)+G(1+q)\) is translation invariant as a local
function of arbitrary binary strings. Such a function is constant
because distant windows can be assigned independently. Evaluation
on the all-zero and all-one strings gives that constant as
\(p\cdot u\bmod2\). Thus summing over one antiperiodic cycle yields
\[
                    M f(0)+p\cdot u\bmod2.
\]
Likewise the sum of the displacement in direction \(i\) on the
cycle equals \(p_i\bmod2\), by telescoping \(q(j)+q(j+p_i)\).
This displacement sum is unchanged by any change of height of
the same twist on the original orbit, since the difference of
the heights is periodic. Multiply by \(R\) and then by the
constant row weight on the orbit, and sum over orbits to get
(1).

**Boundary.** This theorem concerns one fixed function summed
uniformly in a square-invariant row, with the stated freedom
to vary the control height. It allows no inference that a rule
depending specifically on the popcount height must collapse.
The [correction coupling distinct pairs](fermat-centered-carry-products.md#the-carry-between-pairs)
uses a global count, outside this local hypothesis.

## Finite controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_carry_grid_rigidity.py)
separates all 961 differences of the indicated square at \(F_4\).
On the two-by-two window, exhaustive testing of all 256
complement-invariant rules on all 512 three-by-three neighborhoods
gives 32 stable rules representing all eight triples of constant
and direction coefficients. It tests those rules on the quotients
by \((a,0),(s,b)\) with \(1\le a,b\le3\), \(0\le s<a\),
both possible bits on each twist and every base assignment.

    python3 -B 04-computation/experiments/fermat_carry_grid_rigidity.py

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
F4 distinct difference orbits 961
2 by 2 stable rules, output types 32 8
torus assignments with shear and twists 7736

99995dec9bc2eba65f17ce9c2d5d65716864a9e4180b87499dc389038ad1aaf8 fermat_carry_grid_rigidity.py
58274ff9e17f2a3f57feb189927d97c61a714bc18e2a313367dd96b5ec52d5dc stdout
```

</details>
