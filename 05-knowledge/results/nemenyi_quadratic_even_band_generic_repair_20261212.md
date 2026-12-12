# Even quadratic bands typically have to pay the repair cost

[Ramanujan's even-band result](./ramanujan_quadratic_even_rung_quadratic_parity_and_dyadic_repair_cost_20261212.md) gives the exact repair charges and proves that the positive ones occur infinitely often. For **fixed nonsquare $W\equiv1\bmod8$**, the relevant charge is actually generic: among squarefree fields where the specified first sheet passes its all-prime test, the fraction admitting the rational-rational minimum tends to **zero**. The fixed-sheet minimum is therefore $2W+2$ for density one when $M$ is even and $2W+8$ for density one when $M$ is odd. These are relative densities within the set of legal first coordinates, not among all quadratic fields.

Use the notation of the even-band result: $P>1$ is odd squarefree, $M>0$, $\gcd(M,U)=\gcd(M,P)=1$, $M^2+U^2=P^2 W$, $c$ ranges over positive even integers, $D=c^2+1$ is squarefree, and
\[
 A=(Mc+U)/P>0,\quad B=(Uc-M)/P,\quad MB=UA-PW .
\]
Require $A,B$ to be integral. Call a field first-legal if every prime divisor of $A$ is inert in $\mathbb Q(\sqrt D)$. Write $L(X)$ for the number of first-legal fields with $A\le X$ and $Z(X)$ for the number also having every prime factor of $B$ split (absolute value for either numerator). Finitely many initial fields do not matter. We show
\[
 Z(X)\ll_{P,M,U} X/\log X,\qquad
 \frac{L(X)}{X/\log X}\longrightarrow\infty .
\]

## The zero-repair branches miss one class at every large prime

Away from the finite set dividing $2PMUW$, at a prime $\ell$ dividing either $A$ or $B$, the quadratic character of $D$ is that of $W$, from the identities in the even-band note. If $(W/\ell)=+1$, forbid $A\equiv0\bmod\ell$. If $(W/\ell)=-1$, forbid $A\equiv PW/U\bmod\ell$. Every zero-repair field therefore avoids **one class per prime**. This is dimension one, not two half-dimensional bounds that require independence.

For a squarefree $d$ built from the good primes, the simultaneous forbidden classes give a single residue class modulo $d$, with count $X/d+O(1)$ among $A\le X$. The standard dimension-one Selberg upper bound (e.g. [Selberg sieve lecture notes](https://mathweb.tifr.res.in/Documents/Publications/Lectures/tifr55.pdf)) gives $O(X/\log X)$. More explicitly its weights supported on $d\le z$ give the main bound $X/G(z)$ with $G(z)=\sum_{d\le z,\ (d,2PMUW)=1}\mu^2(d)/\varphi(d)\gg\log z$. The weights have absolute value at most $d/\varphi(d)$, so the $O(1)$ remainders cost at most $O(z^4)$ by the crude bound $d/\varphi(d)\le d$. Take $z=X^{1/8}$. This upper bound never needs squarefreeness of $D$ or primality of either coordinate.

## Legal first coordinates outnumber the sieve upper bound

Set $d_0=1$ if $M$ is even and $d_0=2$ otherwise. Use $A=d_0 s$ with $s$ odd. Fix one reduced progression $s\equiv s_0\bmod Q$ such that $c=(P d_0s-U)/M$ is even, the quadratic character $(s|W)$ is $+1$, and the primes of $Q$ impose no square obstruction on $D$. Here $(\cdot|W)$ denotes the Jacobi symbol, with its finite support excluded from $s$. To choose the progression:

* At the odd primes of $M$, solve $P d_0s\equiv U\bmod M_{\rm odd}$ and refine to make $c\equiv0$ at those primes. The residue is reduced by primitivity.
* At primes dividing $P$, keep $s$ a unit; the identity $M^2D/P\equiv-2d_0sU\bmod\ell$ gives valuation one. These primes are disjoint from those of $M$.
* At the conductor primes of $W$, use the reduced class $1$ modulo each prime, giving character $+1$, and refine away from a root modulo its square if necessary. The conductor is coprime to $M$; at overlaps with $P$ the square test is already automatic. Other primes dividing $W$ can likewise be included in $Q$ with unit classes avoiding their possible square roots.
* At 2, if $M$ is even, $U$ is odd and choosing $P s\equiv U\bmod 2^{v_2(M)+1}$ makes $c$ even with $s$ odd. If $M$ is odd then $W\equiv1\bmod8$ forces $U\equiv0\bmod4$ and every odd $s$ gives $c\equiv2\bmod4$.

Now let $r$ be a fixed odd prime outside $Q$ inert in $\mathbb Q(\sqrt W)$, and put $s=r a$ with $a$ prime in the reduced class $s_0r^{-1}\bmod Q$. The prime $a$ is inert in $\mathbb Q(\sqrt W)$ since the product character is $+1$. Except for the finite excluded primes and $a=r$, both $r$ and $a$ are inert in $\mathbb Q(\sqrt D)$ whenever $D$ is squarefree, since $M^2D\equiv P^2W$ at either prime divisor of $s$. The additional factor 2 when $d_0=2$ is inert by $c\equiv2\bmod4$.

For fixed $r$ the [quadratic prime-input squarefree sieve](./nemenyi_quadratic_threshold_infinite_all_prime_generators_20261212.md) applies to the affine function $c=(P d_0ra-U)/M$ on the prescribed progression. The main density constant relative to all primes $a$ is bounded below independently of $r$: the fixed class contributes $1/\varphi(Q)$, at $r$ the value of $D$ is a unit, and at every remaining prime at most two reduced classes modulo its square are bad. The lower bound is the positive fixed product $1/\varphi(Q)\cdot\prod_{\ell\nmid Q,\ \ell\ge3}(1-2/[\ell(\ell-1)])$. The threshold in the asymptotic may depend on $r$; no uniform sieve remainder is invoked.

Sum over any fixed finite bank of inert primes $r$. The families with distinct $r$ have only finitely many overlaps, since an equality $r a=r'a'$ with prime factors and $r\ne r'$ requires $a=r'$, $a'=r$. Thus the liminf of $L(X)/(X/\log X)$ is bounded below by a fixed positive constant times $\sum_r1/r$ over that bank. The reciprocals of inert primes diverge by the prime number theorem in reduced progressions for the nontrivial quadratic character. Taking the finite bank arbitrarily large proves the divergence claimed.

Finally, for $M$ even every legal $A$ is odd and $B$ is even, so every nonzero repair is $+2$ by the exact charge formula. For $M$ odd all legal $A$ are even, and $4\mid A$ would force $4\mid c$ and split 2, which is impossible. Hence $A\equiv2\bmod4$, $c\equiv2\bmod4$, and $B$ is odd; the nonzero repair is $+8$. Combining with $Z(X)/L(X)\to0$ proves the stated typical costs. For concrete parameter choices, $(P,M,U)=(5,4,47)$ has $W=89$ and typical cost $180$; $(5,1,32)$ has $W=41$ and typical cost $90$. No assertion of infinitely many zero-repair fields or global absolute-shtuka gluing is made.
