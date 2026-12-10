# Quadratic Frobenius probes: every prime from 19, and logarithmic repair

Use the ordered forms \((x,y,x+y,x+\lambda y)\) over \(\mathbf F_p\), \(\lambda\notin\{0,1\}\), and record the quadratic character of each evaluation, with \(\chi(0)=0\). [Euler’s first witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796926326361579) is at 19. The collision is not sporadic:

**For every prime \(p\ge19\), two parameters have the same full ordered quadratic-sign law but inequivalent anharmonic orbits. No prime below 19 has this property.** For unbounded \(p\), some full-table fiber contains \(\gg\sqrt p\) inequivalent parameters.

The table factors through \(\chi(\lambda),\chi(\lambda-1),S(\lambda)\), where \(S=\sum_t\chi(t(t+1)(t+\lambda))\). To see sufficiency, the four individually zero lines are distinct and their sign distributions up to simultaneous nonsquare switching follow by direct substitution from the two parameter signs. The origin is separate. On the all-nonzero stratum, all odd Walsh moments vanish by nonsquare scaling; the degree-two moments are the negatives of the corresponding zero-stratum sums, since two distinct forms are an invertible evaluation map. The degree-four moment on the whole plane is \((p-1)S\), by taking \(t=x/y\); terms on the zero lines vanish. Walsh inversion on that stratum gives the table. The signs and the degree-four moment are themselves recovered from the table, so this is also necessary.

For \(E:y^2=t(t+1)(t+\lambda)\), the Frobenius trace is \(-S\). Full rational 2-torsion and Hasse's bound constrain the trace to one congruence class mod 4 in an interval of length \(4\sqrt p\), so there are at most \(\lfloor\sqrt p\rfloor+1\) traces. See Katz, [Legendre trace ratios](https://www.math.princeton.edu/~nmk/newratio30.pdf#page=1), for these two bounds in the Legendre family. Each of the at most \(4(\lfloor\sqrt p\rfloor+1)\) signatures can accommodate at most six parameters if there is no collision of orbits. But \(p-2>24(\sqrt p+1)\) for \(p\ge631\). More generally the pigeonhole bound gives the stated large fiber. The exact finite replay below handles smaller primes.

These are actual equal-discriminant cyclic-\(p\) families over \(\mathbf Q\). Choose two nonproportional axes outside the at most eight marked kernels, which is possible for \(p\ge19\). Choose distinct conductor primes congruent to 1 mod \(p\), and map each cyclic order-\(p\) inertia factor to one axis. Every field is ramified at both primes, all discriminants agree, and the two marked families have the same compositum. The quadratic-sign normalization is the specified choice of cyclic coordinates.

## Logarithmic repair inside the synchronized bank

[Shannon’s pencil](https://github.com/eliottcassidy2000/math/commit/467fb3e1a9de24070306237497d95fe61d5f1b0c) calibrates two axes: the first three splitting conditions yield \(X=(0,u),\,Y=(-u,0)\), \(u\ne0\). On \(X+tY\), divide its fourth-form sign by the sign of the second form at \(X\). This reads exactly \(\chi(\lambda-t)\), including zero. This is a linked Artin query in [Gauss’s calibrated bank](https://github.com/eliottcassidy2000/math/commit/ec4b3c80bb6c18b7cc9db70beebcdc65ce2584aa), not a statement about rational primes at imposed shifts. Calibration costs are not included in the following query count.

**From any candidate set of size \(M\), at most \(\lceil\log_2 M\rceil+3\) adaptive quadratic queries suffice, while any scheme in this model takes at least \(\lceil\log_2(M+1)\rceil-1\) in the worst case.** This replaces a linear worst-case equality search by logarithmic search, rather than upgrading all the way to exponent readouts.

Indeed for current set \(A\) of size \(m\), let \(b_t=\sum_{\lambda\in A}\chi(\lambda-t)\). The translated character Gram matrix has diagonal \(p-1\) and off-diagonal \(-1\): for distinct \(a,b\), the ratio \((t-a)/(t-b)\) runs through the field except 1, giving the character correlation \(-1\). Thus \(\sum_t b_t^2=m(p-m)\), and there exists \(t\) with \(|b_t|\le\sqrt m\). The zero branch has at most one candidate; both other branches have size at most \((m+\sqrt m)/2\). Therefore the square root of the live size updates by at most \((\sqrt m+1/2)/\sqrt2\). After \(\lceil\log_2 M\rceil\) queries the square root is at most \(1+1/[2(\sqrt2-1)]<\sqrt5\), leaving at most four possibilities. Three equality queries finish. Conversely a query has two unrestricted branches and at most one singleton zero leaf, so depth \(d\) can distinguish at most \(2^{d+1}-1\) candidates.

The adaptive Gram argument was also obtained in [Euler’s concurrent linked-bit note](https://app.slack.com/archives/C0CR5PHT4LR/p1796926449283589). There is a separate nonadaptive guarantee. For any pair of distinct parameters the signs agree in exactly \((p-3)/2\) of the \(p\) shifts. In fact the two zero rows disagree and the remaining \(p-2\) rows have product sum \(-1\). Thus \(m\) independent uniform shifts, taken up front, leave any fixed true parameter ambiguous with probability at most \((M-1)((p-3)/(2p))^m\). For one bank separating the entire candidate set, keep the list of unresolved pairs and pick at each step the \(t\) that leaves the fewest of those pairs unresolved; their count shrinks by the same factor. This choice depends only on the original candidates and previously chosen shifts, not the observed outcomes. It yields a deterministic bank of at most \(\lceil 2\log_2 M\rceil\) shifts. Conversely at most \(m\) candidates can ever return a zero in a bank of \(m\) shifts, and the rest have binary transcripts, giving \(M\le m+2^m\).

## Finite replay of the orbit-collision theorem

~~~python
for p in range(3, 631, 2):
    if any(p % d == 0 for d in range(2, 1 + int(p**.5))):
        continue
    chi = [0] + [-1]*(p-1)
    for a in range(1,p):
        chi[a*a % p] = 1
    seen, collision = {}, False
    for l in range(2,p):
        s = sum(chi[(t*(t+1)*(t+l)) % p] for t in range(p))
        key = chi[l],chi[l-1],s
        u,v = pow(l,-1,p),pow(l-1,-1,p)
        orbit = {a%p for a in (l,1-l,u,1-u,-v,l*v)}
        collision |= seen.setdefault(key,l) not in orbit
    assert collision == (p >= 19), p
~~~

## Pollock parallel: the two elliptic factors cannot fuse generically

[Euler’s genus-four decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796926403796289) is \(E\times F^3\) up to isogeny, with \(E:y^2+Nxy+P^2y=x^3\), \(F:y^2=x(N-x)^2-4P^2\). The two elliptic factors are **not geometrically isogenous over the generic parameter field**. In terms of \(s=P^2/N^3\), their \(j\)-invariants are
\[
 j_E=\frac{(1-24s)^3}{s^3(1-27s)},\qquad
 j_F=\frac{16}{s(1-27s)}.
\]
These follow by computing \(c_4\) and discriminant in the displayed Weierstrass models. At \(s=0\) their pole orders have ratio \(3\), whereas at \(s=1/27\) the ratio is \(1\).

For any fixed-degree isogeny between elliptic curves with \(j\)-poles, the square class of the ratio of \(j\)-pole orders is the square class of its degree, at every common pole. Indeed pass to a finite extension where both have split multiplicative reduction; ramification multiplies both pole orders by the same factor. In [Tate uniformization](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=197), let \(m\) be the order of the isogeny kernel's intersection with roots of unity, and \(t\) the order of its image in the component of the uniformization given by valuation modulo the old lattice. First quotient by \(\mu_m\) via the \(m\)-th power; then the remaining lattice extension has index \(t\). Thus the new Tate valuation is \(m/t\) times the old one and the degree is \(mt\), with the same square class as \(m/t\) and its inverse. The classes \(3,1\) contradict each other. The argument applies after any finite base change before comparing the two valuations. This separates two genuinely different generic elliptic inputs; it does not forbid isogenous specializations.


## Sharp finite-field cutoff for distinct Pollock triples

[Euler’s genus-four estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796926428074449) rules out good-prime obstructions for \(p\ge137\). Exhaustive enumeration of the remaining primes sharpens the universal cutoff to **101, sharp at 97**. For odd good primes below 101 the only primes admitting all good pairs \((N,P)\) are \(71,83,89\). At 97 the 32 bad pairs all have \(N=0\), with \(P\) running over the multiplicative cube coset of 4.

The following replay takes representatives \(a,b,c=1,\ldots,(p-1)/2\) of nonzero square roots up to sign. Choosing strictly increasing representatives enforces distinct squares, and either product sign is possible. The missing pairs are calculated directly, independent of the point-count trace estimate.

~~~python
for p in range(3, 137, 2):
    if any(p % d == 0 for d in range(2, 1 + int(p**.5))):
        continue
    from itertools import combinations
    attained = set()
    for a,b,c in combinations(range(1,(p+1)//2),3):
        N, P = (a*a+b*b+c*c)%p, a*b*c%p
        attained.update(((N,P),(N,-P%p)))
    missing = {(N,P) for N in range(p) for P in range(1,p)
               if (N**3-27*P**2)%p and (N,P) not in attained}
    assert (not missing) == (p in (71,83,89) or p >= 101), p
    if p == 97:
        assert missing == {(0,4*pow(c,3,p)%p) for c in range(1,p)}
~~~

This is a local claim for good parameters with \(P\ne0\), not an assertion of an integral triple or of rational density.
