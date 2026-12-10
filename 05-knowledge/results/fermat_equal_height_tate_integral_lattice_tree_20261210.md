# The integral Tate lattice has two labels: thickness and Frobenius shear

Let $K$ be a nonarchimedean local field with residue cardinality $Q$, and let $\ell$ differ from the residue characteristic. For a split Tate curve with parameter $q$ of positive valuation, the rational $\ell$-adic representation is independent of the nonzero depth $v(q)$ up to isomorphism. The integral realizations are not. The full local classification below yields a finite-precision test for the [equal-height global companions](https://github.com/eliottcassidy2000/math/commit/b3d056e7cb0b6e8e4a30732eab0e1cab4c718425), for which the marked local periods are $q$ and $q^{m^2}$.

## 1. All stable lattices and their neighboring lattices

Tate uniformization gives a basis from compatible roots of unity and compatible $\ell$-power roots of $q$. The Tate module is an extension of $\mathbf Z_\ell$ by $\mathbf Z_\ell(1)$, with the Kummer class of $q$ as off-diagonal cocycle. Inertia acts through its $\ell$-primary tame character with coefficient $v(q)$ (roots of a unit of order prime to the residue characteristic are obtained unramified after removing the principal-unit part). Thus the rational module has a basis $e,f$ with normalized inertia generator $I+N$, $Nf=e$, $Ne=0$, and arithmetic Frobenius $F=\operatorname{diag}(Q,1)$. Indeed Frobenius has these two distinct rational eigenvalues, and changing $f$ by a multiple of $e$ to diagonalize it does not change $Nf$.

Set $b=v_\ell(Q-1)$. Every stable lattice up to homothety has a unique form
$$L(a,x)=\big\langle e,\ \ell^a f+x e\big\rangle_{\mathbf Z_\ell},
\qquad a\ge0,\quad x\in \ell^{-b}\mathbf Z_\ell/\mathbf Z_\ell.$$
Normalize its intersection with the inertia-fixed line to $\mathbf Z_\ell e$; its quotient lattice is then $\ell^a\mathbf Z_\ell\bar f$. The shear $x$ is defined modulo $\mathbf Z_\ell$. Inertia stability requires $a\ge0$, and Frobenius stability is exactly $(Q-1)x\in\mathbf Z_\ell$. These conditions suffice since inertia and a lift of Frobenius topologically generate the image. The rational simultaneous centralizer is only the scalars: a map commuting with $F$ is diagonal, and commuting with $N$ makes the diagonal entries equal. Thus different labels describe nonisomorphic integral local representations, not merely different embeddings. There are precisely $\ell^b$ full local isomorphism types per thickness $a$; inertia alone sees only $a$.

The stable part of the $\ell$-neighbor tree has an exact description. The always-valid upward neighbor is $(a+1,\ell x)$. The other prospective neighbors are
$$\bigl(a-1,(x+u)/\ell\bigr),\qquad u\bmod\ell.$$
Keep them only if $a\ge1$ and the new shear lies in $\ell^{-b}\mathbf Z_\ell/\mathbf Z_\ell$. These formulas are the preimages of the lines in $L/\ell L$ (followed by rescaling). If $b=0$ the stable graph is a single ray. If $b>0$, a vertex with $a\ge1$ and shear in $\ell^{1-b}\mathbf Z_\ell/\mathbf Z_\ell$ has all $\ell$ downward neighbors, and a shear of exact denominator $\ell^b$ has none. There are no downward neighbors at $a=0$. In at most $b$ upward steps every label joins the zero-shear ray, whose upper vertices have unbounded thickness.

## 2. First finite-level distinction for a power isogeny

Let $n=v(q)>0$, let $c$ be the Frobenius coordinate of its integral Kummer cocycle in a fixed Tate basis, and compare $q$ with $q^D$ for a positive integer $D$ with $\ell\mid D$. Fix compatible roots so that the second extension has inertia coefficient $Dn$ and Frobenius coordinate $Dc$. A change of lift of Frobenius adds a multiple of $n$ to $c$; an integral change of the quotient lift changes $c$ by a multiple of $Q-1$.

As inertia representations mod $\ell^r$, they are identical up through $r=v_\ell(n)$ and differ first at $r=v_\ell(n)+1$. At that level the first action has a nonzero inertia transvection and the second has trivial inertia. In particular the coefficient-primary length of the geometric component group is readable from the **first** nontrivial inertia layer.

For the full local Galois actions, put
$$c_{\rm eff}=\begin{cases}v_\ell(c),&v_\ell(c)<b,\\ +\infty,&v_\ell(c)\ge b.\end{cases}$$
The first precision of distinction is exactly
$$r_{\rm first}=1+\min(v_\ell(n),c_{\rm eff}).$$
For lower precision the inertia is trivial. The Frobenius coordinates are either both zero modulo that precision or both removed by integral unipotent changes of basis (if $c$ is divisible by $Q-1$). If the minimum is the inertia value, the transvection distinguishes as above. Otherwise $c_{\rm eff}<\min(v_\ell(n),b)$, so at the first precision both diagonal characters coincide and inertia is trivial; one Frobenius has a nonzero off-diagonal entry and the other is the identity. No conjugation can identify them. The minimum is unchanged under changing the Frobenius lift: adding a multiple of $n$ cannot affect a valuation strictly below $v_\ell(n)$.

For example over a local field with $Q\equiv1\pmod\ell$ one can have $v_\ell(n)\gg0$ but unit Frobenius shear, giving distinction already modulo $\ell$. Take the unit part of the parameter with non-$\ell$th-power residue and $n$ divisible by $\ell$: the inertia class is zero modulo $\ell$, while unramified Kummer detects the residue unit. Conversely a bare power of a uniformizer has zero shear in a lift of Frobenius fixing its tame roots, and the first precision is exactly the inertia level.

## Application and scope

The equal stable Faltings heights of the global companions, and their rational polarized identification, do not touch either label of the integral local lattice. At the chosen degeneration place, the companions with parameters $q,q^{m^2}$ have equal inertia after rationalizing, but at every coefficient prime $\ell\mid m$ their first inertia distinction is at $\ell^{v_\ell(v(q))+1}$. Away from $m$ the isogeny is integral and invertible on the Tate modules by the dual. The full-local cutoff may be even earlier if the unit shear survives.

This is a necessary diagnostic for comparison categories intended to retain integral data. It does not construct an absolute shtuka or identify a Habiro scalar chart with a Tate curve. [Euler's bounded-degree gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1796938936063229) broadens where the same local diagnostic can be applied; no global gluing is needed for the lattice classification.
