# A smooth fourth map of degree 12 with a genus-ten base

Let \(D(t)=t^{12}-33t^8-33t^4+1\), \(F(X)=X^3-36X\), and \(E:Y^2=F(X)\). Write \(B\in\mathbb Z[t]\) for a nonzero primitive polynomial of degree at most two, considered modulo sign. For a nonzero rational \(\lambda\), take the normalized cubic base curve
\[
             S:\quad F(X)=q(t),\qquad q(t)=\frac{\lambda^2 D(t)}{B(t)^6}.
\]
This construction prescribes the ordinate \(Y=\lambda w/B^3\) of a fourth map, with \(w^2=D(t)\). Intersecting this horizontal line with the elliptic curve prescribes the three conjugate points. It makes their elliptic trace zero by the chord law. The remaining question is whether the base \(S\) has genus zero.

**PROVED positive control.** Set \(B=53t^2+1,\ \lambda=1/53\). Then \(S\) is geometrically connected of genus ten. It is a non-Galois cubic cover of the \(t\)-line, since the finite critical fibers have transposition inertia. Over this base the three inherited maps and the displayed fourth map are rational and independent. All twelve seed branch fibers split completely over their individual branch fields: there \(X=0,6,-6\) are distinct simple roots. This includes the six requested marked points above the two conjugate seed values, with all three individual labels specified.

More precisely let \(C:w^2=D(t)\), \(C'=S\times_{\mathbb P^1_t}C\) normalized, and \(\pi:C'\to C\). The extension \(w\) is quadratic over \(\mathbb Q(S)\) since the nontrivial quadratic field \(\mathbb Q(t)(w)\) cannot be a subfield of a degree-three extension. The map
\[
                   f:C'\longrightarrow E,\qquad (t,X,w)\longmapsto(X,\lambda w/B^3)
\]
has degree twelve. Indeed \([\mathbb Q(S):\mathbb Q(X)]=\deg q=12\) by the bidegree of its irreducible equation. Both source and target of this function \(X\) then acquire one quadratic extension. The equation has three distinct points in a generic horizontal fiber, so \(\pi_* f=0\) in the rational Hom group. Under the level-88 pairing test the three old norms are \(24,24,12\), and the Gram matrix including \(f\) is **\(\operatorname{diag}(24,24,12,12)\)**. The new squared residual is 12. The smooth double cover \(C'\to S\) is branched at 36 places above the seed roots, giving genus 37. Thus this fourth copy exists in characteristic zero, with the extra genus of the base quantified. The test gives a lower bound of four on the multiplicity of \(E\). [Inherited maps and the push–pull pairing](../cubic_ogg_cycle_ports_20261130/PAIRING.md)

## Why the cube denominator is forced at the smallest full-label degree

**PROVED.** Allow any rational horizontal ordinate \(Y=R(t)w\), and suppose that each of the twelve seed branch fibers on the parameter cubic splits with all three labels \((0,0),(6,0),(-6,0)\). Then \(q=R(t)^2D(t)\) has at least twelve zeros, so \(\deg f=\deg q\ge12\). Equality forces its entire zero divisor to consist precisely of those twelve simple zeros. In reduced coordinates \(R=A/H\) a nonconstant numerator gives further zeros or higher multiplicity at these twelve. Thus \(A=\lambda\) is constant, \(H\) is coprime to \(D\), and \(\deg H\le6\). Homogenize \(H\) to degree six, counting its missing degrees as multiplicity at infinity. A root of multiplicity \(m\) is a pole of \(q\) of order \(2m\).

If \(S\) is connected and rational, its cubic projection has total ramification four. Every root of \(H\) with \(3\nmid m\) uses two units, so there are at most two such roots. Their multiplicities must sum to zero modulo 3. If there are two, they have residues 1 and 2 modulo 3 and therefore lie in distinct Galois orbits. Both are rational, as are their unique totally ramified preimages on \(S\). Thus \(S\) is a rational line even if one began only with geometric genus zero. Sending these two marked source and target points to \(0,\infty\) identifies the cubic over \(\mathbb Q\) with \(u\mapsto a u^3\). This real map has one real preimage over every real nonbranch value. It cannot deliver three real marked preimages over the seed value \(-1+\sqrt2\). It follows that every pole multiplicity is divisible by three, so the rational homogeneous sextic \(H\) is a scalar times a cube of a rational binary quadratic. This proves that the search below includes every minimal-degree *horizontal* solution of the stated bounded height after normalization in the fixed seed coordinate. A trace-zero elliptic triple can also lie on a line of nonzero slope, which changes this ansatz.

## An entire rational coefficient can be eliminated exactly

**PROVED with a finite-exact input.** For every primitive \(B=a t^2+b t+c\) with \(|a|,|b|,|c|\le53\) there are just three exceptional pairs \((B,|\lambda|)\) under the sign convention on \(B\). There are **512,929** denominators modulo sign, or 130,879 representatives under \(t\mapsto-t,1/t\). The computation covers every \(\lambda\in\mathbb Q^*\), of unrestricted height and with arbitrary 53-adic valuation. Apart from the table below, every member is geometrically connected of genus ten. There is no connected rational cubic in this census.

| \(B\) | \(|\lambda|\) | Rational root \(r(t)\) of \(F(r)=q\) | Residual quadratic |
|---|---:|---|---|
| \(t\) | 1 | \((t^4+1)/t^2\) | genus 3 |
| \(t^2-1\) | 8 | \(-2(t^4+6t^2+1)/(t^2-1)^2\) | genus 3 |
| \(t^2+1\) | 8 | \(-2(t^4-6t^2+1)/(t^2+1)^2\) | genus 3 |

The exceptional rational root is a section of the seed cover in each case. Thus choosing its rational component loses the requested non-Galois degree-three extension.

### Why a finite computation controls every \(\lambda\)

The degree-three map \(F\) has two finite branch values \(\pm48\sqrt3\) of index 2 and the branch value \(\infty\) of index 3. At a point of the \(t\)-line above either finite branch value, the base-changed ramification contribution is 1 for odd multiplicity and 0 for even multiplicity. At a pole of \(q\) it is 2 if the pole order is prime to 3 and 0 otherwise. These are the local cycle types after raising the original inertia permutation to the local multiplicity. Write \(g=\gcd(D,B^6)\), and put \(N=D/g,\ Q=B^6/g\). The fixed squarefree seed makes \(n=\deg(N/Q)=12-\deg g\). Off the finite critical exceptions there are \(2n\) simple finite contributions. The only poles of order prime to 3 are the \(\deg g\) shared roots, which have order \(6e-1\) when \(B\) has a root of multiplicity \(e\). A pole at infinity has order divisible by 3. Hence generic total ramification is always **24**.

To change that number, some critical value of \(N/Q\) must equal \(\pm48\sqrt3/\lambda^2\). The point at infinity has image either rational or infinite. For the finite points take the squarefree part \(J\) of \(N'Q-NQ'\), removing roots shared with \(Q\). Form
\[
                   R(v)=\operatorname{Res}_t(J,N-vQ).
\]
The required critical values are conjugate with minimal polynomial \(v^2-6912/\lambda^4\). It suffices to factor \(\gcd(R(v),R(-v))\) and inspect the even quadratics \(v^2-c\) for which \(6912/c\) is a rational fourth power. This computes every exceptional \(|\lambda|\). The binary-quadratic symmetries \(t\mapsto-t,1/t\) preserve \(D(t)/B(t)^6\) up to the indicated reparameterization, since \(D\) is even and reciprocal. Orbit representatives have \(0\le a,b\le53,\ -a\le c\le a\). Expanding their orbits recovers the independent primitive count \(\tfrac12\sum_{d\le53}\mu(d)((2\lfloor53/d\rfloor+1)^3-1)=512929\). A direct nonquotiented computation checks the height-six box and the shell with a coefficient of absolute value 53 and all other coefficients in the small box or \(\{\pm53\}\). At each survivor a second calculation factors \(\lambda^4N^2-6912Q^2\), adds the degrees of the factors of odd multiplicity, and adds \(2\deg g\) for the poles. All three totals are 8, as recorded by the replay.

For any reducible cubic over the geometric function field there would be a root \(r(t)\) with \(F(r)=q\), giving \(\deg r=n/3\le4\). The remaining quadratic in \(X\) has discriminant \(144-3r^2\), with at most \(2\deg r\le8\) odd points above its two simple zeros and no odd poles. Its entire ramification therefore totals at most 8. This rules out reducibility for every member of total 24. Riemann–Hurwitz gives \(2g(S)-2=-6+24\), proving genus ten. In the three factored controls the quadratic has eight branch points, giving genus three.

Run \(\texttt{gp -s 192M -fq horizontal_search.gp}\) in this directory. It computes the normalized coefficient counts, the complete critical-value exceptions, the actual odd-multiplicity sums, and all three rational-root controls. It also tests a denominator sharing a quadratic factor with \(D\) and the explicit denominator-53 genus-ten example. [PARI replay](horizontal_search.gp)
