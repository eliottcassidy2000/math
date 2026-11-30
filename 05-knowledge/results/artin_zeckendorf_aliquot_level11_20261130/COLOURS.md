# Which primes can one uniform shift of a tournament packing transfer read?

**PROVED.** For the normalized weight-two level-11 newform and a good prime $p$, the two-state packing transfer of a unit-spacer tournament ribbon can be shifted by an integer multiple of the identity to give the Hecke characteristic polynomial precisely when $a_p$ is odd. Both the shift and the signed number of cycle colours are then unique. The colour magnitude equals $(4p+1-a_p^2)/4$ and each fixed magnitude occurs at only finitely many primes. These are statements about this particular integral transfer. **CITED** inputs are the usual Hecke recurrence, the elliptic model and ordinary CM lifting. **FINITE-EXACT** includes all primes, without a cutoff on $p$, for every colour magnitude through 25 and for magnitude 243.

## Recovering an entire local factor from cycle packings

Let $T_m$ be the tournament with anchors $v_0,\ldots,v_m$, one spacer vertex between consecutive anchors, all arcs forward except $v_i\to v_{i-1}$. Put $U_m(t)=\sum t^{\#\text{cycles}}$ over all packings of vertex-disjoint directed odd cycles, including the empty packing. The incoming [ribbon theorem](../zeckendorf_aliquot_permutohedron7_20261130/README.md) gives a Zeckendorf address for every packing. A seam is active when a cycle crosses it. Appending an inactive seam has one choice from either state. Starting an active run has weight $t$ and extending a run has two choices. On column vectors in inactive/active order the transfer is therefore
\[
 C_t=\begin{pmatrix}1&1\\t&2\end{pmatrix}.
\]
In particular $U_m(2)=3^m$ is the ordinary tournament Hamilton count, and $U_m(1)=F_{2m+1}$ counts the uncoloured packings. For $t=-k$, $k\ge1$, it is a signed count with $k$ colours for each cycle and one minus sign per cycle.

The polynomial of $C_t-cI$ has trace $3-2c$ and determinant $c^2-3c+2-t$. Matching these to $a_p,p$ forces
\[
             c=(3-a_p)/2,\qquad t=(a_p^2-1)/4-p.
\]
These values suffice, and are integers exactly at odd trace. Hasse's bound and $a_p^2\equiv1\bmod4$ give $t\le-1$. Cayley–Hamilton and the upper-right entry 1 give, at every exponent $m\ge0$,
\[
              a_{p^m}=\big[(C_t-cI)^{m+1}\big]_{12}.
\]
Thus a local parity test for the elliptic point count decides when the same idle transition can be used in both packing states. If different diagonal shifts are allowed, $C_{-p}-\operatorname{diag}(1,2-a_p)=\left(\begin{smallmatrix}0&1\\-p&a_p\end{smallmatrix}\right)$ works at every good prime. [Elliptic curve and newform](https://people.math.harvard.edu/~elkies/nature.html#11) · [The unconditional finite and GRH primitive-root parity laws](LEVEL.md)

At $p=3$, the parameters are $c=2$ and $t=-3$. The upper-left entry of $(C_{-3}-2I)^m$ also equals $a_{3^m}$, by its initial values $1,-1$ and the recurrence. Let $I_j$ count signed three-coloured packings on $T_j$ whose final seam is inactive, with $I_0=1$. Then $I_j=U_{j-1}(-3)$ for $j\ge1$. Expanding the power gives the integer formula
\[
              a_{3^m}=\sum_{j=0}^m\binom mj(-2)^{m-j} I_j .
\]
All $I_j$ can be taken on prefix subribbons of a single $T_m$. For example at $m=3$ the four terms are $-8,12,12,-11$, summing to $a_{27}=5$. This signed transform and the aliquot sum $s(3^m)=(3^m-1)/2$ can therefore be read from one ribbon. Modulo seven the signed colour $-3$ becomes four ordinary colours. The two Frobenius roots shift by 2, explaining the four-colour rule in [the one-bit decoder](FIBRES.md).

## Two signed readings recover the ordinary Hamilton count

Let $A_m=a_{3^m}$ and $A_{-1}=0$. On this family the passage to signs can be reversed.
\[
                  H(T_m)=A_m^2+A_m A_{m-1}+3A_{m-1}^2 .
\]
Both inputs are given by the preceding signed sums on prefixes of the **same** tournament. For a direct proof let $Q(x,y)=x^2+xy+3y^2$. The Hecke move $(x,y)\mapsto(-x-3y,x)$ multiplies $Q$ by 3. Start at $(1,0)$, and use $H(T_m)=3^m$. Thus $s(H(T_m))=(Q(A_m,A_{m-1})-1)/2$ is also recovered exactly. At $m=3$ the pair $(5,-2)$ gives $25-10+12=27$ paths.

There is a uniqueness statement behind this identity. Write $\alpha,\beta=(-1\pm\sqrt{-11})/2$. In the maximal order $\mathbb Z[\beta]$, $Q(x,y)$ is the norm of $x-\beta y$. The primes $(\alpha)$ and $(\beta)$ above 3 are distinct, of norm 3, and their product is $(3)$. Every ideal of norm $3^m$ is $(\alpha)^j(\beta)^{m-j}$, already principal. The only units are $\pm1$. Hence $Q(x,y)=3^m$ has exactly $2(m+1)$ integral solutions. For $m\ge1$ exactly four have $\gcd(x,y)=1$, since a mixed factorization is divisible by 3 and each pure power is primitive. The identity $\alpha^m=A_m-\beta A_{m-1}$ identifies the pair computed on the tournament. Negation and conjugation $(x,y)\mapsto(x+y,-y)$ give the other primitive solutions. This recovers the Hecke pair from the ordinary count up to those exact symmetries.

At 7 the quadratic form is anisotropic modulo 7, since its discriminant $-11$ is nonsquare. Every nonzero represented integer has even 7-adic valuation. Thus both 7 and 21 are missing from this norm model. An ordinary tournament of height 105, with 7-adic valuation one, is already supplied by the [prime-13 binary blue gate](../blue_gate_collatz_octant_20261130/WALKS.md). This hostile example locates the boundary of the norm explanation for the Chan–Pak gaps.

## The Frobenius discriminant bounds the colour palette

Write $k=-t$ and $D=1-4k$. A good prime realizes $k$ precisely when $a_p^2-4p=D$. At this level every good prime with odd trace has ordinary reduction. For $p\ge5$ this follows from $|a_p|<p$ and $a_p\ne0$. The two small traces are $a_2=-2,a_3=-1$. The order $\mathbb Z[\pi_p]$ of Frobenius has discriminant $D$. Its endomorphism overorder has discriminant $D/d^2$ for some $d$ with $d^2\mid D$. Here $D\equiv1\bmod4$, so the integral quotients are again quadratic order discriminants.

Define the monic integral polynomial
\[
                   B_D(X)=\prod_{d^2\mid D}H_{D/d^2}(X)
\]
over positive $d$, with $H$ the Hilbert class polynomial. Ordinary CM lifting gives $B_D(j(E))\equiv0\bmod p$ at every such prime. Since $j(E)=-122023936/161051$ is a nonintegral rational number, $B_D(j(E))$ is nonzero. Hence only finitely many primes can realize a fixed colour count. The required number of colours tends to infinity along any infinite increasing sequence of good odd-trace primes. This uses fixed order discriminant, a stronger condition than merely prescribing a Frobenius field. [Enge and Sutherland, §2](https://eprint.iacr.org/2010/031.pdf) · [Bisson and Sutherland on the Frobenius and endomorphism orders](https://arxiv.org/abs/0902.4670)

For an effective sieve use the second level-11 model $G:y^2+y=x^3-x^2$, with $j(G)=-4096/11$. Isogeny gives both curves the same Frobenius trace at good primes. A candidate prime must divide the gcd of the two numerators of $B_D(j(E))$ and $B_D(j(G))$. Factoring that gcd and computing $a_p$ on the resulting finite list is exhaustive. [The two curves in isogeny class 11-A](https://people.math.harvard.edu/~elkies/nature.html#11)

For instance, at $k=3$ the discriminant is $-11$, the class polynomial is $X+32768$, and the gcd is $12288=2^{12}\cdot3$. Only $p=3$ has the prescribed trace discriminant. Across all $1\le k\le25$ the complete list is

| Colour magnitude $k$ | All realizing good primes $p$ | $a_p$ |
|---:|---:|---:|
| 3 | 3 | −1 |
| 5 | 5 | 1 |
| 19 | 31 | 7 |
| 23 | 23 | −1 |

In the last row $a_{23}$ has absolute value one; its sign is determined by $5\mid24-a_{23}$. The weight corresponding to $a_{353}=-21$ is $k=243=3^5$. Its prime candidates are $2,29,353,54751,19231081,18513505575031$. Exactly 353 qualifies. Thus 31 and 353 are each determined by the *colour magnitude* of their uniform packing transfer. Earlier, [the signed metagraph construction](../eta11_signed_metagraph_bundle_20261130/README.md) identified their coefficients with marked signed packets. Neither construction gives ordinary path counts 7 and 21.

The historical five values $\{3,5,11,17,41\}$ get an exact interpretation here. Sending $d$ to $(d+1)/4$ takes the five class-number-one discriminant magnitudes $11,19,43,67,163$ to exactly that set. Including 3 and 7 on the discriminant side adds 1 and 2 on the colour side. The rational point of order five explains the entire split. At every good prime $a_p\equiv p+1\pmod5$, so
\[
     1-4k=a_p^2-4p\equiv(p-1)^2\pmod5 .
\]
Consequently $k\bmod5\in\{0,3,4\}$. This immediately eliminates $1,2,11,17,41$ from the seven Heegner colours, while the remaining two, 3 and 5, occur at primes 3 and 5. The CM calculation above proves uniqueness at each surviving colour. Group structure on the level-11 curve thus decides precisely which elements of the Heegner list survive this packing model.

There is a stronger local test at 25. The level-11 isogeny class contains two curves joined by a cyclic rational 25-isogeny (the degree matrix is checked in the replay). For good $p\ne5$ the Frobenius is upper triangular modulo 25 in a basis starting with that cyclic kernel. Its discriminant is a square modulo 25. In particular $k\equiv4\pmod5$ forces $1-4k\equiv0\pmod{25}$, i.e. $k\equiv19\pmod{25}$. The first such colour, 19, is the unique colour of the prime-31 transfer with trace 7. [Elkies on the 25-isogeny](https://people.math.harvard.edu/~elkies/nature.html#11)

**Reproduction.** Run `gp -fq -s 64M colours.gp` from this directory. It factors the common numerators, certifies each candidate factor as prime, evaluates its trace, checks all seven Heegner colours, and compares the shifted transfer to the Hecke recurrence for all good odd-trace primes through 500 and exponents through 12.
