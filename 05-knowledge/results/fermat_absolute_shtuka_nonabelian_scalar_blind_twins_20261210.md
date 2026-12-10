# Nonabelian Artin twins invisible to scalar degree-two cohomology

December 10, 2026. The [arithmetic local-duality test for the joint carrier](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md) distinguishes the full local subgroup inflation test from the tests on scalar classes of the global finite group. This note supplies actual number fields where that distinction is strict: the arithmetic regular markings have exponent two and three, respectively, while every scalar $H^2$ class of the common Heisenberg group inflates to zero in both. Their abelian subextension and their marked ramified decomposition–inertia profiles also agree.

## A high-congruence realization

Fix an odd prime $\ell$ and a nonabelian finite $\ell$-group $P$ of exponent $\ell^a$. Choose an order-$\ell$ element $z\in Z(P)\cap[P,P]$. Such an element exists: the conjugation action on any nontrivial normal $\ell$-subgroup has a nontrivial fixed-point subgroup by the class equation, and a nonidentity fixed element can be powered to order $\ell$.

By the Scholz–Reichardt theorem with the Scholz condition at precision $a+1$, choose $L/\mathbb Q$ with group $P$, unramified at $\ell$, and such that each ramified prime $q$ satisfies $q\equiv1\bmod\ell^{a+1}$ and has decomposition equal to inertia. These inertia groups are cyclic. This precise version follows by induction from [Serre, Topics in Galois Theory, Definition 2.1.2 and Theorem 2.1.3](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=25).

At an unramified place all degree-two scalar classes of its finite decomposition group inflate trivially, since the quotient map factors through $\widehat{\mathbb Z}$, which has $\ell$-cohomological dimension one. At a ramified place with cyclic decomposition of order $\ell^b$, the unique nonzero line of $H^2(C_{\ell^b},\mathbf F_\ell)$ is the class of the central extension $C_{\ell^{b+1}}\to C_{\ell^b}$. Its inflation is zero precisely when the local quotient lifts. For a totally tamely ramified quotient of order $\ell^b$ this is equivalent to $\ell^{b+1}\mid q-1$: local reciprocity splits the pro-$\ell$ abelian quotient of $G_{\mathbb Q_q}$ into an unramified $\mathbb Z_\ell$ and the cyclic $\ell$-part of $\mathbf F_q^\times$. The inertia character lifts exactly when that cyclic factor has enough order; the unramified value can always be lifted. Thus all local tests vanish for $L$, and for each quotient of $P$.

## Change only the depth of one central inertia branch

Let $S$ be the ramified primes of $L$ together with $\ell$. Put $K=\mathbb Q(\mu_\ell)$, $M=K(s^{1/\ell}:s\in S)$, and $K_2=\mathbb Q(\mu_{\ell^2})$. The Kummer Galois group over $K$ has cyclotomic-scalar conjugation by $\Delta=\operatorname{Gal}(K/\mathbb Q)$, because the radicands are rational. In contrast, $\Delta$ acts trivially on the Galois group of $LK_2/K$: $L$ is disjoint from $K$ by degree and from $K_2$ by its being unramified at $\ell$. The intersection of $M$ with $LK_2$ over $K$ is therefore trivial, since any common quotient is both cyclotomic-scalar and trivial under $\Delta$, and $\ell$ is odd. This is the same disjointness mechanism as [Serre's Lemma 2.1.9](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=29).

Chebotarev now gives infinitely many primes $q_+$ split completely in $LM$ and with trivial Frobenius in $K_2/K$, and infinitely many $q_-$ split in $LM$ with nontrivial Frobenius in $K_2/K$. Thus both are $1\bmod\ell$, but only $q_+$ is $1\bmod\ell^2$. In the unique cyclic degree-$\ell$ subextension of $\mathbb Q(\mu_{q_\pm})$, every prime of $S$ splits (its residue is an $\ell$th power by the Kummer condition). This subextension is disjoint from $L$, as it is ramified at the new prime and has prime degree.

Write $\rho:G_{\mathbb Q}\twoheadrightarrow P$ for $L$ and $\chi_\pm:G_{\mathbb Q}\twoheadrightarrow\mathbf F_\ell$ for these cyclic extensions. Define two new epimorphisms
$$
 \rho_\pm(\sigma)=\rho(\sigma)z^{\chi_\pm(\sigma)} .
$$
They are homomorphisms by centrality and surjective by disjointness. Their abelian quotients agree with that of $\rho$ verbatim. At old ramified primes the local maps are unchanged. The new ramified place has $D=I=\langle z\rangle$ in both cases because it splits in $L$; there are no other new ramified places. Thus the paired ramified places have identical marked cyclic subgroups, not identical residue-characteristic labels. Every other decomposition group is cyclic unramified.

## The full carrier separates the twins

The good local condition holds at $q_+$ and fails exactly at $q_-$ by the cyclic lifting test. The [joint carrier local-duality theorem](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md) therefore gives $\theta_+=0$ and $\theta_-\ne0$ for the joint second obstruction with its finite, generally nontrivial coefficient module. The regular marking unit never splits on the source for a nontrivial $\ell$-group: the only invariant functional on a transitive regular lattice is a multiple of summation, which kills the constant vector. The third obstruction lies in $\operatorname{Ext}^3$ from a finite coefficient module to $\mathbf F_\ell$, zero by odd-primary cohomological dimension two over $\mathbb Q$. Hence the exact source exponents are two and three.

More generally the bad field's quotient by any proper normal subgroup $U$ has exponent three exactly when the image of $z$ is nontrivial; if $z\in U$ the quotient has exponent two, or one for the trivial quotient. Indeed the new bad local cyclic subgroup either survives with order $\ell$ or disappears, and no other place gives an obstruction. Every nontrivial quotient of the good marking has exponent two.

## All scalar degree-two classes can be blind

Take $P=U_3(\mathbf F_\ell)$, generated by order-$\ell$ matrices $x,y$ with $z=[x,y]$ central of order $\ell$. The restriction
$$
 H^2(P,\mathbf F_\ell)\longrightarrow H^2(\langle z\rangle,\mathbf F_\ell)
$$
is zero, not only on Bocksteins and decomposable classes. To see this, take any central extension of $P$ by $C_\ell$ with lifts $X,Y$. All triple commutators lie in the central kernel, so are central of exponent dividing $\ell$. The class-three power commutator identity yields $[X^\ell,Y]=[X,Y]^\ell$ times a triple commutator to exponent $\binom{\ell}{2}$, up to the commutator convention. The triple contribution is one since $\ell$ is odd, and the left side is one since $X^\ell$ is in the central kernel. Thus $[X,Y]$ has order $\ell$ and splits the extension on $\langle z\rangle$.

For $\rho_+$ all local scalar inflations vanish. For $\rho_-$ they vanish at old and unramified places as before; at $q_-$ every scalar class from $P$ restricts to zero already on $\langle z\rangle$. The scalar local-global injection over $\mathbb Q$ ([Serre, Lemma 2.1.5](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=27)) shows that both inflation maps from *all* of $H^2(P,\mathbf F_\ell)$ are zero. In this group every nontrivial normal subgroup contains the center, so even all proper marked quotient fields are identical between the twins. The difference strictly requires the nonscalar joint carrier, not just a more complete list of global scalar classes. This full scalar invisibility uses the Heisenberg commutator argument; the central-twist exponent comparison works for every nonabelian finite odd $\ell$-group as above.

The good twin provides actual Habiro exponent-at-most-two controls after pullback using [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The bad twin supplies a nonabelian analytic survival test with no scalar substitute; the source nonvanishing does **not** prove analytic survival.
