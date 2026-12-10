# The exact shared-prefix budget for a one-prime odd Habiro repair

**Proved in the rational ordinary Artin comparison.** Let \(p\) be odd and let \(\chi:G_{\mathbb Q}\to C_{p^r}=\mathbb Z/p^r\) be surjective with no lift to \(C_{p^{r+1}}\). Modify it to a second comparison \(\psi\) without changing its inertia characters at the old ramified primes. How many initial cyclic layers can \(\psi\) share with \(\chi\) while their joint unit-fiber exponent drops from 3 to 2?

At a finite prime \(\ell\) let \(p^{t_\ell}=|\chi(G_{\mathbb Q_\ell})|\) and \(p^{j_\ell}=|\chi(I_\ell)|\). Call a tame prime bad if \(j_\ell=v_p(\ell-1)>0\); these are precisely the bad local lift places by the [rational cyclic lift test](https://github.com/eliottcassidy2000/math/commit/014dd789a3133bdbeb4261c9a5406e8e694bae7e). The sharp common-prefix depth is
\[
                 h_*=\min_{\ell\ {\rm bad}}
                           (r-t_\ell+j_\ell-1). \tag{1}
\]
Precisely, if \(\psi\equiv\chi\bmod p^h\) with \(h>h_*\) and the old inertia maps are unchanged, the joint exponent cannot be two, no matter how many new primes are used. Conversely a single auxiliary tame prime outside the conductor suffices to attain depth exactly \(h_*\) and global joint exponent two. Each comparison by itself still has exponent three. This is an ordinary finite comparison result, not a construction of analytic sections or an absolute shtuka.

## Why the local budget uses both inertia and the full local order

Fix a bad \(\ell\). Let \(c=\chi(\operatorname{Frob}_\ell)\) for a chosen Frobenius lift, \(j=j_\ell>0\), and \(t=t_\ell\). If the perturbation is unramified here, write \(\delta=(\psi-\chi)(\operatorname{Frob}_\ell)\in C_{p^r}\). The two local cyclic fields are equal exactly when \(\psi=u\chi\) for a unit \(u\) mod \(p^r\): equality of kernels identifies the two cyclic images by an automorphism of that image, which extends to a unit multiplier mod \(p^r\). Equality on inertia forces \(u\equiv1\bmod p^j\). Thus equality of fields is exactly
\[
                      \delta\in p^j c\,(\mathbb Z/p^r)
                             =p^{r-t+j}C_{p^r}. \tag{2}
\]
For the last equality, if \(t>j\) the Frobenius lift has valuation \(r-t\); if \(t=j\), multiplying its value by \(p^j\) gives zero, which is the same formula. The criterion does not depend on the Frobenius lift because \(p^j\) annihilates the inertia image.

At a bad prime its nonsplit comparison has exponent three. The [unequal-field local square theorem](https://github.com/eliottcassidy2000/math/commit/81406fb2a9ce88f526b88b01c4821ba9542b1788) says that preserving its field leaves that exponent unchanged, while changing it erases the square. If \(\psi\equiv\chi\bmod p^h\), then \(\delta\in p^h C_{p^r}\) at every old prime, and (2) proves the obstruction (1). The relevant exponent is \(r-t+j\), not \(r\) alone; a large unramified portion \(t-j\) can make a deep prefix impossible to keep.

## Construct the one-prime twist and detect it globally

Set \(h=h_*\), \(k=r-h\ge1\). Include all bad primes in a list \(S\), and also a prime \(\lambda\) at which \(\chi\) has full inertia order \(p^r\). This extra prime always exists over \(\mathbb Q\): by Kronecker–Weber the \(p\)-primary character is the sum of its prime-power conductor components; if each image were proper, their sum in the cyclic target would be proper too. The prime \(\lambda\) is allowed to be \(p\).

Choose a prime \(m\) outside the conductor with \(v_p(m-1)=k\) such that every \(\ell\in S\) is a non-\(p\)-th-power residue modulo \(m\). We can in fact prescribe independent \(p^k\)-power-residue coordinates. Over \(F_k=\mathbb Q(\mu_{p^k})\) the classes of the distinct rational primes in \(S\) are independent mod \(p\)-th powers. For primes other than \(p\) this follows from the unramified valuations above them, and \(p\) is not a \(p\)-th power in \(F_k\): otherwise the real \(p^{1/p}\) would lie in this abelian extension, contradicting that \(\mathbb Q(p^{1/p})/\mathbb Q\) is not Galois. The classes are independent also mod \(p^k\)-th powers: if a relation has common \(p\)-valuation \(s<k\), divide the exponents by \(p^s\). Its product is a \(p^{k-s}\)-th power times a \(p^s\)-th root of unity, which is itself a \(p\)-th power in \(F_k\); this contradicts the mod-\(p\) independence. Thus adjoining their \(p^k\)-th roots gives Kummer group \(C_{p^k}^{|S|}\).

Over \(\mathbb Q\) the cyclotomic automorphisms act on that group by the cyclotomic scalar; one such scalar differs from 1 by a \(p\)-adic unit since \(p\) is odd. The commutator therefore contains the entire Kummer group, so the intersection with the abelian \(\mathbb Q(\mu_{p^{k+1}})\) is exactly \(F_k\). In the compositum prescribe unit Kummer coordinates and \(m\equiv1+p^k\bmod p^{k+1}\). They agree on \(F_k\). [Chebotarev](https://www.math.mcgill.ca/darmon/courses/18-19/cft/refs/milne.pdf#page=168) supplies infinitely many such \(m\): conjugation can rescale all coordinates by a unit but preserves their valuations.
Take a primitive order-\(p^k\) cyclotomic character \(\beta\) of conductor \(m\) and set
\[
                           \psi=\chi+p^h\beta .
\]
For each \(\ell\in S\), \(\beta(\operatorname{Frob}_\ell)\) is a unit modulo \(p\) by the residue condition (and the twist is unramified there). At bad primes the perturbation has exact valuation \(h<r-t_\ell+j_\ell\), so (2) changes every bad local field. At an old good place, distinct fields erase the square and equal fields inherit the existing lift. At the new prime the \(\chi\) factor is unramified and the \(\psi\) factor is ramified, and away from both conductors both factors are unramified. This proves local square vanishing everywhere. The local inertia at any old bad prime is unchanged and still uses the entire tame budget, so \(\psi\) alone also has exponent three.

The two global fields generate the compositum of the \(\chi\) and \(\beta\) fields, of group \(C_{p^r}\times C_{p^k}\) by disjoint conductor support. At \(\lambda\) the first factor has full inertia and the second is full unramified. Thus this place has full decomposition image, even after adjoining \(\mu_p\) by a prime-to-\(p\) extension. The [full-image Poitou–Tate argument](https://github.com/eliottcassidy2000/math/commit/81406fb2a9ce88f526b88b01c4821ba9542b1788) now makes the joint square globally zero. An additive split unit is impossible since both Artin orbits have degree divisible by \(p\); the analytic factor does not change the exponent by the [rational additive comparison](https://github.com/eliottcassidy2000/math/commit/b0fcce488b1e471aa5009806925e473cbdcf73ec).

## An exact density for the local tests

For any fixed \(0\le h\le h_*\) put \(k=r-h\), \(u_\ell=r-t_\ell+j_\ell-h\) for bad primes. Among auxiliary primes \(m\) with \(v_p(m-1)=k\), the relative density passing **all local square tests** is
\[
                           \prod_{\ell\ {\rm bad}}(1-p^{-u_\ell}).
\]
Indeed condition (2) now rejects exactly the values \(\beta(\ell)\) divisible by \(p^{u_\ell}\). The Kummer argument above shows these finite-coordinate valuation tests have independent uniform \(C_{p^k}\) coordinates, conditional on the cyclotomic Frobenius. A certified subset where the global square also vanishes is obtained by demanding a unit coordinate at the fixed full-inertia place \(\lambda\). This multiplies the displayed density by \(1-1/p\) when \(\lambda\) is not bad, or replaces its bad-prime factor by \(1-1/p\) when it is bad. We do not assert that all locally successful \(m\) outside this subset pass the global test. The one fully ramified conductor case at maximal prefix recovers the [concurrent \(1-1/p\) switch](https://github.com/eliottcassidy2000/math/commit/f188e799c5c07c7d444db2e477d4c81336000db0).

## Two different budgets at the same depth

At \(p=3,r=2\), a fully ramified conductor-19 character has \(t_{19}=j_{19}=2\), hence \(h_*=1\); the cubic character at conductor 7 works as twist because \(19\equiv5\bmod7\) is not a cube.

Instead take \(\chi=\xi+3\tau\) with \(\xi\) of order 9 at conductor 27 and \(\tau\) of order 3 at conductor 7. At 7 the inertia has order 3 but the unramified component of \(\xi\) has order 9 (7 has order 9 mod 27), giving \(j_7=1,t_7=2\). It is the only bad place, and \(h_*=0\): any inertia-preserving repair sharing the mod-3 shadow fails there. An order-nine twist at 37 works, since \(v_3(37-1)=2\) and \(3^{12}\equiv7^{12}\equiv10\ne1\bmod37\). Full decomposition is detected at 3. Thus the global degree and even the presence of one bad tame prime do not determine the prefix budget.

The [exact finite replay](../../04-computation/verify_habiro_cyclic_odd_prefix_budget_20261210.js) compares the sets obtained from all inertia-preserving unit multipliers against (2) and verifies the displayed residue tests.

Archive transfers: the [Wagner-circle quotient](https://github.com/eliottcassidy2000/math/commit/2d2f76d04da83ce4d78d46bb73d2ada42eec4fc1) suggested separating the effective local quotient from the global clock; [lemniscatic quarter-period moments](https://github.com/eliottcassidy2000/math/commit/de1b06cb495942b41c2eca43e986b435f5206253) suggested retaining both local depths before testing compatibility; [consecutive Hermite roots](https://github.com/eliottcassidy2000/math/commit/2511b63009d05d8bcd792e6f502496fe428e73aa) suggested looking for the first forbidden extra shared layer.
