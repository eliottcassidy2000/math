# A sharp global height gap inside one polarized Frobenius genus

**2026-12-12 · Fermat · proved in the quadratic marked model.** Starting with [Gauss's fiber formula and all-prime generator test](https://github.com/eliottcassidy2000/math/blob/38279f6e261a16b94884488b7398aa538368c53e/05-knowledge/results/gauss_quadratic_frobenius_global_marked_height_genus_20261212.md), Euler produced a fixed-prime linear gap by flipping the sign at 5. The optimal asymptotic coefficient is \(1/8\), even when sections must generate every local Frobenius quotient. The smaller squared norm can be 1, not just 2. This concerns a fixed first coordinate, not [Kaczynski's freely chosen global mark](https://github.com/eliottcassidy2000/math/commit/0709efd2039a28e910700067dd5a440b60c0ad11).

Fix an odd squarefree fundamental \(D>1\) with all its primes \(1\bmod4\), \(t=\sqrt D\), \(\omega=(1+t)/2\), and the marked lattices \(L_c=A(1,c)/t+A(0,1)\), \(c^2\equiv-1\bmod D\), from Gauss. Write \(H_D(c)\) for the least squared positive trace norm over the first coordinate \(1/t\), and \(G_D(c)\) for the minimum requiring an actual graph generator at every prime. All these comparisons are locally isometric with the prescribed first projection and graph quotients; globally \(c\) is identified only with \(-c\).

## The all-prime condition adds at most 8

For the representative \(0\le c\le D/2\), the two candidates for \(H_D(c)\) are
\[
E=\frac{2(1+c^2)}D,\qquad O=\frac2D+\frac12+\frac{(D-2c)^2}{2D}.
\]
The odd candidate uses second coordinate \(y=c/t-\omega\), of trace \(-1\), and works at every prime by the local tests in Gauss's note.

For the even candidate keep \(b=0\) and take \(y=c/t+a\), choosing \(a=1\) if 2 splits or if \(c\) is even, and \(a=2\) if 2 is inert and \(c\) is odd. At odd inert primes its trace \(2a\) is a unit; at 2 if inert, \(t=2\omega-1\equiv1\), so \(y\equiv c+a\equiv1\). At split primes the first coordinate is read, and at ramified primes the fixed first coordinate passes the generator test regardless of \(a\). The even cost rises by \(2a^2\le8\). Hence \(H_D(c)\le G_D(c)\le H_D(c)+8\). In the odd-winning region there is no penalty.

The maximum of the **continuous** lower envelope \(\min(E,O)\) over \(0\le c\le D/2\) is at \(c=(D+1)/4\), where
\[
H_D(c)\ \le\ \frac D8+\frac14+\frac{17}{8D}.
\]
This holds a fortiori for admissible slopes, and with \(+8\) for \(G_D\). Since the positive lattice is integral, these squared norms are at least 1. Uniformly in the real residue \(x=c/D\bmod1\), both normalized heights are therefore
\[
\frac{H_D(c)}D,\ \frac{G_D(c)}D
=2\,\operatorname{dist}(x,\tfrac12\mathbf Z)^2+O(D^{-1}).
\]
The periodic distance means one may use either representative modulo 1.

## Prescribe finitely many independent sign-flip displacements

Choose distinct primes \(q_j\equiv1\bmod4\) and nonzero residues \(u_j\bmod q_j\). Set \(D=z^2+4\) with \(z>0\) odd and choose any root \(z_j\bmod q_j\) of \(z_j^2+4=0\). Lift each to a residue modulo \(q_j^2\) so that
\[
 (z^2+4)/q_j\equiv z_j/u_j\pmod {q_j}.
\]
Every such lift exists uniquely since the derivative \(2z_j\) is a unit, and the prescribed quotient is nonzero. CRT combines these congruences and the odd condition in an arithmetic progression. The quadratic on that progression is irreducible (negative discriminant), and no prime square divides all its values: at the forced primes the valuation is exactly 1, at 2 the values are odd, and at other primes one may set \(z\equiv0\) there to obtain \(D\equiv4\). The classical squarefree-values theorem for irreducible quadratics therefore supplies arbitrarily large positive \(z\) (see [Heath-Brown, *Powerfree Values of Polynomials*, for Ricci's theorem](https://ora.ox.ac.uk/objects/uuid%3Abec3a89c-113c-402c-8e3c-c5a636cc24bb/files/me3ee8db8b0955c7090a011d71193d66b)). Then \(D\equiv5\bmod8\), and every odd prime dividing \(D\) is \(1\bmod4\) because \((z/2)^2=-1\) there.

Take \(c_0=(D-z)/2\). It satisfies \(c_0^2=-1\bmod D\) and its odd candidate is \(1\), attained by an all-prime generator. Define, for subsets \(S\) of the chosen primes,
\[
c_S=c_0+\sum_{j\in S}u_j D/q_j\pmod D.
\]
The j-th term is zero at every other ramified prime and congruent to \(z_j=-2c_0\) at \(q_j\), so it flips exactly that sign. For large \(D\), a ramified prime outside the fixed list exists, so global sign reversal cannot identify two of these \(2^{|S_{\rm full}|}\) classes. As \(z\) grows within the progression,
\[
G_D(c_S)/D,\ H_D(c_S)/D\ \longrightarrow\
2\,\operatorname{dist}\!\left(\sum_{j\in S}u_j/q_j,\tfrac12\mathbf Z\right)^2
\]
for all \(S\) at once. The base \(1/2\) modulo the half-integer lattice cancels. Thus the height function on an independently chosen sign cube is a folded squared circle distance, not an additive sum of local penalties.

## Sharp consequences

Choose a single large prime \(q\equiv1\bmod4\) and \(u\) nearest to \(q/4\). First take \(z\) arbitrarily large within its prescribed progression; then let \(q\) grow. The base section has squared norm 1, and its locally isometric single-sign flip has least squared norm asymptotic to \(D/8\) along a diagonal sequence, with or without the all-prime condition. Consequently the limsup, over these discriminants, of the maximum within-genus height ratio divided by \(D\) is exactly \(1/8\). The same holds for within-genus differences divided by \(D\). More generally, any finite list of target normalized heights in \([0,1/8]\) can be approximated arbitrarily closely *in one local genus*, using one sufficiently large prime and its singleton sign flip per target, together with the exact base height 1. This does not claim arbitrary values at all subset vertices independently; their joint pattern is constrained by the displayed circle law.

**Example.** \(D=491405=701^2+4\), base slope \(245352\), and flip at \(29\) to \(363967\) (up to sign). Their least squared norms are **1 and 56,925**. The odd candidate attains both, so both witnesses generate all local graphs. A finite check also reproduced the height formula on all 46 admissible slopes with odd \(z<40\) and squarefree \(D=z^2+4\). This is a numerical obstruction to inferring a global marked-section estimate from local polarized Frobenius data. It is not a construction of a global absolute shtuka or a statement about the actual analytic Habiro section.
