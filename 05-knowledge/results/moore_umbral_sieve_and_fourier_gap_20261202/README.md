# Umbral extrapolation of the Moore triples: what the seventh value can decide

Take only the consecutive triples with first legs 3, 5, 7, 9, 11, and 13, in the given order. The coordinates have degrees 1, 2, and 2 on this interval. With \(x=0\) for the first row, Newton interpolation is
\[
 t(x)=3+2x,\qquad b(x)=4+8x+4\binom{x}{2},\qquad c(x)=b(x)+1.
\]
The increments in \(b\) are \(8,12,16,20,24\); the next is 28, hence \(x=6\) gives \((15,112,113)\). The degree parameter \(d(x)=(b(x)+2)/2=3+4x+2\binom x2\) gives 57. This uses the assumed consecutive-parameter Pythagorean family (or the unique interpolation of degree at most two); arbitrary interpolation of the coordinates alone need not obey that model.

## An exact finite-difference sieve

The same rows reconstruct the polynomial
\[
Q(t)=4b^2-16=(t^2-1)^2-16=t^4-2t^2-15.
\]
Five samples already determine it in degree at most four. The negative constant \(Q(0)=-15\) is what the integrality test reads, not the rate of growth of the hypotenuse. In the Moore model, \(16d(d-2)=Q(t)\), and the [trace constraint](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) demands \(t\mid d(d-2)\); since \(t\) is odd this is equivalent to \(t\mid Q(t)\). Thus the rational-spectrum sieve sees \(t\mid15\). The six inputs have remainders \(0,0,6,3,7,11\); the seventh has remainder zero. Under the Moore identity, after the seventh every later row of this triple family fails, but this is a sieve of candidates, not constructions.

## The existence bit is not the interpolated coordinate

The six existence bits are \(1,1,0,0,0,0\). The degree-five Newton interpolant is
\[
P(x)=1-\binom{x}{2}+2\binom{x}{3}-3\binom{x}{4}+4\binom{x}{5}.
\]
It predicts \(P(6)=5\), which is not a bit. Both \(P(x)-5\binom{x}{6}\) and \(P(x)-4\binom{x}{6}\) agree at all six supplied positions and are integer valued on integers, but give 0 and 1, respectively, at position 6. This demonstrates failure of an unrestricted interpolation rule, not the logical independence of Moore(57) from the graph axioms. Similarly, even if the sieve's zeros on the entire remaining tail are imposed, the two Boolean candidate indicator sequences \(1,1,0,0,0,0,\epsilon,0,\ldots\) satisfy all those constraints.

In the language of [Rota–Kahaner–Odlyzko](https://experts.umn.edu/en/publications/on-the-foundations-of-combinatorial-theory-viii-finite-operator-c/), \(\Delta=e^D-1\) and \(\Delta\binom{x}{j}=\binom{x}{j-1}\). Just as \(D e^x=e^x\), \(\Delta 2^x=2^x\). Make this exact by the binomial transform of the Boolean sequence: \(B_n=\sum_j\binom nj a_j=1+n+\epsilon\binom n6\). Its exponential generating function is \(e^z(1+z+\epsilon z^6/6!)\). When all \(a_j=1\), the same transformation gives \(2^n\) and \(e^{2z}\). Thus the discrete/continuous transform carries the unknown bit faithfully; it does not supply it. Dividing by \(e^z\) simply recovers the input.

## A continuous witness, and the exact discrete condition it misses

There is an explicit real symmetric, zero-diagonal, row-sum-57 matrix satisfying *all* of the unweighted Moore polynomial equation over the reals. Use the discrete Fourier basis on \(\mathbb Z/3250\). Assign eigenvalue 57 to the constant mode, 7 to the Nyquist mode and the conjugate pairs with indices \(1,\ldots,864\), and \(-8\) to the remaining 760 conjugate pairs. The inverse Fourier transform gives a real symmetric circulant \(A\), with multiplicities \(1,1729,1520\). Its diagonal is uniformly zero by the trace, and the values of \(x^2+x-56\) on the three modes are \(3250,0,0\); hence
\[
 A^2+A-56I=J.
\]
The missing condition is entrywise \(0\le A_{ij}\le1\). For **any** real symmetric solution with diagonal zero and row sums 57, the diagonal equation says \(\sum_j A_{ij}^2=\sum_j A_{ij}=57\). With the entrywise interval in force, every \(A_{ij}(1-A_{ij})\) is nonnegative and their sum is zero, so each entry is 0 or 1. In other words the interval condition would finish the construction, not merely approximate it.

This explicit circulant, or any other circulant solution of the same type, cannot have every entry in that interval. If it did, its adjacency would be a degree-57 Cayley graph of a cyclic group. In a simple undirected Cayley graph of an abelian group, two allowed steps \(a,b\) with \(b\ne\pm a\) produce the four distinct vertices \(0,a,a+b,b\) of a square. This violates the Moore equation. More generally the same Fourier count can be made at the two known positive odd degrees using their spectral multiplicities. It is a model of the numerical identities, not a decoder from spectra to contacts.

A precise non-circulant target is a real orthogonal projection \(P\) of rank 1729 in \(\mathbf1^\perp\) with diagonal \(1729/3250\) and all off-diagonal entries in \([-1/750,49/750]\). Then \(A=-8I+15P+65J/3250\) solves the equations and lies in the interval entrywise, so it produces an actual graph. Conversely a Moore graph yields the projection. The width of the allowed interval is \(1/15\); an averaging/umbral argument would need simultaneous control of each entry, not only moments or Fourier multiplicities. The degree-57 case remains open; see also [Less is Moore](https://arxiv.org/abs/2610.04815).
