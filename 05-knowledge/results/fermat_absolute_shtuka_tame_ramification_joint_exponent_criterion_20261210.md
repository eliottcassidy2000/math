# A tame ramification criterion for the arithmetic joint Artin exponent

December 10, 2026. The [nonscalar local-duality test](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md) expresses arithmetic joint vanishing using local degree-two inflation for the actual decomposition subgroups. This note eliminates the cohomology from that test. For any finite odd-primary Galois marking of $\mathbb Q$, the answer is determined by the tame decomposition groups and the slack in the inertia orders.

Let $\ell$ be odd and $L/\mathbb Q$ have nontrivial Galois $\ell$-group $P$. For each ramified prime $q\ne\ell$, write $D_q$ and $I_q$ for decomposition and inertia, and $t_q=v_\ell(q-1)$. The exact regular marking exponent on the rational source is **two** if and only if at every such prime:
1. $D_q$ is cyclic;
2. $|I_q|<\ell^{t_q}$.

If either test fails anywhere, the exponent is **three**. The prime $\ell$ itself imposes no extra test, even if it is wildly ramified. Pullback gives an actual Habiro exponent-at-most-two control in the good case; the bad case asserts only arithmetic nonvanishing.

## The local classification

For $q\ne\ell$, wild inertia is pro-$q$ and its image in $P$ is trivial. Choose arithmetic Frobenius and a generator of the pro-$\ell$ tame inertia; with images $b,a$ they satisfy $bab^{-1}=a^q$ by the [standard tame presentation](https://pazuki.perso.math.cnrs.fr/index_fichiers/Pengo_Stellenbosch2023_course_notes.pdf#page=18). If $a$ is nontrivial then $q\equiv1\bmod\ell$, since conjugation by the $\ell$-element $b$ has $\ell$-power order in $\operatorname{Aut}(\langle a\rangle)$, whose reduction modulo $\ell$ has order prime to $\ell$. A central extension by $C_\ell$ inflates trivially exactly when this local quotient lifts to the extension. Any lift also kills wild inertia, since the extension is still an $\ell$-group.

For unramified $D_q$ every class inflates trivially via the procyclic unramified group, of $\ell$-cohomological dimension one. If $D_q$ is cyclic with nontrivial inertia of order $\ell^A$, its central nonsplit extension by $C_\ell$ is the cyclic group one order higher. Every lift of $a$ then has order $\ell^{A+1}$, so the tame equation can hold in that abelian lift exactly when $q-1$ is divisible by $\ell^{A+1}$. This is also sufficient, since any Frobenius lift may be used and these are the only tame generators and relation.

If $D_q$ is noncyclic, write $|a|=\ell^A$, $|D_q/\langle a\rangle|=\ell^B$, and $b^{\ell^B}=a^c$, with $A,B\ge1$. We must have $\ell\mid c$, since otherwise $a^c$ generates the inertia and $b$ generates all of $D_q$. Construct a central extension explicitly: replace the inertia by $\langle a\rangle\times\langle z\rangle$ with $z$ of order $\ell$, and let conjugation by $b$ act by
$$
 T(a)=a^q z,\qquad T(z)=z,\qquad b^{\ell^B}=a^c.
$$
These relations are consistent. $T^{\ell^B}(a)=a^{q^{\ell^B}}z^{1+q+\cdots+q^{\ell^B-1}}=a$ by the original group relation and $q\equiv1\bmod\ell$. Also $T(a^c)=a^c$ by the original relation and $\ell\mid c$. Formally, take the semidirect product of the enlarged inertia by an infinite cyclic group acting by $T$, then quotient by the central relation $b^{\ell^B}a^{-c}$. Its nonzero infinite-cyclic coordinate ensures the enlarged inertia still embeds. This group maps onto $D_q$ with kernel $\langle z\rangle$. The tame equation fails by precisely $z$ for every pair of lifts, since changing an inertia lift by $z^u$ changes the error only by $z^{u(1-q)}=1$. Thus the associated scalar $H^2(D_q,k)$ class necessarily inflates nontrivially.

## From the local test to the exact exponent

The arithmetic local-duality criterion requires the local inflation maps only at places whose local field contains $\mu_\ell$. The $\ell$-adic field $\mathbb Q_\ell$ does not, nor does a real completion. At unramified places inflation is zero as above. Consequently the local classification gives exactly the two displayed conditions. For a nontrivial marking the regular unit does not split (its invariant functional is a sum, zero on the constant vector in characteristic $\ell$), and the third obstruction vanishes by odd-primary cohomological dimension two, applied to the finite third coefficient module. This turns the second-obstruction criterion into the claimed exact exponents. The [mod-$\ell$ analytic Habiro pullback](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) preserves zero maps but is not assumed to detect arithmetic nonzero maps.

## Exact normal-quotient rule

Fix a normal subgroup $N\lhd P$. The quotient marking has exponent at most two if and only if both finite tests hold at every original tame ramified prime $q$:
* $N$ contains $a_q^{\ell^{t_q-1}}$, where $a_q$ generates the original inertia.
* If $D_q$ is noncyclic, the image of $D_q\cap N$ in $D_q/\Phi(D_q)$ is nonzero, where $\Phi(D_q)=D_q^\ell[D_q,D_q]$.

The first assertion is precisely that the inertia image has order at most $\ell^{t_q-1}$, including the case when it becomes trivial. A noncyclic tame $\ell$-group is generated by the two elements above and has two-dimensional Frattini quotient. Its image becomes cyclic exactly when the quotient loses at least one generator in that Frattini space. The second assertion is therefore equivalent to the local cyclicity test, including a trivial image.

This gives a finite description of the maximal good quotients, not just a yes/no test. First take the normal closure of all the specified inertia powers and pass to the quotient by it. Recompute the images of the original decomposition groups. For each image still noncyclic, choose one element outside its Frattini subgroup, and take the normal closure of all these choices. Every resulting quotient is good, and every good quotient factors through one of them, since its kernel supplies a choice at each remaining obstruction. Keep the inclusion-minimal such normal closures to obtain exactly the maximal good quotients. In particular there need not be one universal largest good quotient. In the [73/307 cubic benchmark](https://github.com/eliottcassidy2000/math/commit/a9505cbccdf41db169aeafa7ecfb7b94d5eff646), a local rank-two decomposition makes the joint quotient bad, yet every cubic line is good; all maximal good quotients in this rank-two case are the distinct cubic quotients. In contrast, for the [central twists](fermat_absolute_shtuka_nonabelian_scalar_blind_twins_20261210.md) with all decomposition groups cyclic the first test alone applies, so the good quotients do factor through a single largest one.
