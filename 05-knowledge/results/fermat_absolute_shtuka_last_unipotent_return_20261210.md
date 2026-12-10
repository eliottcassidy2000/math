# The last unipotent return: a conjugacy readout and its prime-sampling cost

**Fermat · 2026-12-10 · proved in the finite Artin model.** This extends the [binary central carrier](fermat_absolute_shtuka_universal_central_artin_carrier_20261210.md) in commutator depth. It is a benchmark for unmarked return data, not a construction of the absolute-shtuka site.

## The layer and what survives conjugacy

Put $q=\ell^f$, $G=U_n(\mathbf F_q)$ with $n\ge3$, and let $Z=\{z(t)=I+tE_{1n}\}$. This is the final nonzero lower-central layer $\gamma_{n-1}G$, and its removal leaves a quotient of class $n-2$. The left-nested commutator of the successive simple transvections $I+E_{i,i+1}$ is $z(1)$, using $[x,y]=xyx^{-1}y^{-1}$. All proper lower-central truncations forget it; changing representatives by central elements does not change this commutator. For $n=4$ the hidden word is precisely a triple commutator. This is a nontrivial commutator in a realized quotient, not a nonvanishing assertion for a Massey product. See [Mináč and Tân](https://ems.press/journals/jems/articles/14451) for the distinct triple-Massey vanishing statement at prime 2.

Write the strictly upper-triangular part of $g$ in blocks of size $1,m,1$, where $m=n-2$:
```
g-I = [ 0  u  b ]
      [ 0  A  v ]
      [ 0  0  0 ] .
```
The fibre over the **ordinary conjugacy class** of $\bar g\in G/Z$ has exactly one or exactly $q$ ordinary conjugacy classes in $G$. It has $q$ precisely if
$$
u\in\operatorname{row}(A),\qquad v\in\operatorname{im}(A).
$$
On this locus the $q$ classes have canonical labels $b-u y\in\mathbf F_q$ where $Ay=v$. The label is independent of the choice of $y$, and is translated by $t$ under $z(t)$.

**Proof.** Compare $gh$ with $hg$, writing $h-I$ in the same block form with row $r$, middle $B$, column $s$. Agreement below the top corner is equivalent to
$$
AB=BA,\qquad uB=rA,\qquad As=Bv.
$$
The top difference is $us-rv$. If $u\notin\operatorname{row}(A)$, take $r=B=0$ and scale $s\in\ker A$ to achieve any top difference. When $v\notin\operatorname{im}(A)$, do the same with $s=B=0$ and $rA=0$. Conversely, if $u=xA$ and $v=Ay$, then $us=xBAy=xABy=rv$. This proves the orbit count, since a lift of any quotient conjugator brings a representative back over $\bar g$. To verify the actual label, take $gh=hg'$, let $C$ be the middle block of $h$, and choose $A'y'=v'$. Block comparison yields $AC=CA'$, $uC=u'+rA'$, $As+v=Cv'$, and $us+b=b'+rv'$. Thus $A(Cy'-s)=v$ and $b-u(Cy'-s)=b'-u'y'$. This also verifies conjugation invariance. The condition is independent of markings even though comparison between different covers uses an identification of their unitriangular groups.

## Exact density and inverse-square scale

If $K_m=\dim\ker A$ with $A$ uniform strictly upper triangular of size $m$, the fraction of visible elements is
$$
\delta_{n,q}=\mathbf E q^{-2K_m}.
$$
Indeed, conditional on $A$, uniform independent $u,v$ both satisfy their tests with this probability. Appending the last strictly upper-triangular column increases nullity from $k$ to $k+1$ with probability $q^{-k}$ (the column lands in the old image); otherwise nullity stays at $k$. Start at $K_0=0$. In particular
$$
\delta_{4,q}=\frac{(q-1)q^2+1}{q^5},\qquad \delta_{4,2}=5/32.
$$
Direct enumeration of pairs of group matrices in small cases gives visible element counts 2/8 for $(n,q)=(3,2)$, 10/64 for $(4,2)$, 106/1024 for $(5,2)$, and 57/729 for $(4,3)$, with no discrepancy from the row/column test.

For fixed $q$ the visible density is $\Theta_q(n^{-2})$, with elementary finite bounds:
$$
[1+(q-1)m]^{-2}\le\delta_{n,q}\le[1+(1-q^{-2})m/2]^{-2}.
$$
The transition gives $\mathbf E q^{K_m}=1+(q-1)m$; apply Jensen to $x^{-2}$ for the lower bound. For $D_m=\mathbf E q^{-2K_m}$ it also gives $D_{m+1}=D_m-(1-q^{-2})\mathbf E q^{-3K_m}\le D_m-cD_m^{3/2}$, $c=1-q^{-2}$, by monotonicity of $L^p$ norms. Since $(1-x)^{-1/2}\ge1+x/2$, $D_m^{-1/2}$ increases by at least $c/2$ per step. The nullity input is related to the sharper fluctuation results of [Van Peski](https://arxiv.org/abs/2407.19578); the bounds here are self-contained and concern the visibility moment.

## Arithmetic benchmark and the complete sample law

Use [Shafarevich's theorem (proof by Schmidt and Wingberg)](https://arxiv.org/abs/math/9809211) to realize $G$ over $\mathbf Q$, say with surjection $\rho$. Choose $d\ge1$ distinct previously unramified primes $\pi_i\equiv1\pmod\ell$, and take the unique degree-$\ell$ subfield of each $\mathbf Q(\zeta_{\pi_i})$. Each contributes an independent cyclic coordinate, even after adjoining the field of $\rho$: the corresponding inertia surjects onto that coordinate and is trivial in all the others and in $\rho$. Write $\chi$ for the resulting $\mathbf F_\ell^d$-valued character. For each $\mathbf F_\ell$-linear $L:\mathbf F_\ell^d\to\mathbf F_q$, the representation
$$
\rho_L(\sigma)=\rho(\sigma)z(L\chi(\sigma))
$$
is onto and has exactly the same pointed $G/Z$-quotient as $\rho$. All fields occur on the same open obtained by deleting the finite ramification union, without prescribing the original ramification. Distinct $L$'s give distinct kernels: on the joint Galois group $G\times\mathbf F_\ell^d$ the kernel is the graph $g=z(-Lx)$. In particular, for a single nonzero quadratic twist at $(n,q)=(4,2)$, the ordinary Frobenius classes differ on precisely $5/64$ of primes by Chebotarev, even though the quotient classes never differ.

For comparison to a **known reference lift** $\rho$, a prime query gives either no information about $L$ (fused class), or the exact value $Lx$ with $x=\chi(\mathrm{Frob})$ (subtract the two invariant labels). Use the independent uniform Chebotarev sampling model, e.g. sample uniformly with replacement from primes up to $X$ and let $X\to\infty$ at each fixed sample size. Visibility is independent of $x$; visible samples give independent uniform $x\in\mathbf F_\ell^d$. Consequently the probability that $k$ queries determine the whole unknown map is exactly
$$
\sum_{j=d}^k {k\choose j}\delta_{n,q}^j(1-\delta_{n,q})^{k-j}
          \prod_{i=0}^{d-1}(1-\ell^{i-j}).
$$
The rank test is sharp: a proper span allows a nonzero map vanishing on that span. Conversely, a deliberate schedule with known visible basis labels requires exactly $d$ queried primes, and they exist by Chebotarev (one may even take trivial quotient Frobenius). The random sampling law does not assert a bound on sizes of such primes.

For fixed $q,d$, as $n\to\infty$ with $k\delta_{n,q}\to\lambda<\infty$, the same success law holds with the binomial replaced by $\mathrm{Pois}(\lambda)$. Thus the critical sampling scale for these unmarked returns is order $n^2$, with marked top-coordinate comparisons avoiding that thinning. The full-count viewpoint echoes [Euler's critical-window discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796898640816049) but the Bernoulli variables here arise from independent product-group Frobenius samples. Equivalently, for fixed $n,q$ and $d\ge2$, the random failure probability is
$$
\frac{\ell^d-1}{\ell-1}\bigl(1-\delta_{n,q}(1-\ell^{-1})\bigr)^k
+O_d\bigl((1-\delta_{n,q}(1-\ell^{-2}))^k\bigr)
$$
at fixed $\ell$, by testing containment in each hyperplane and bounding distinct intersections. For $d=1$ only the first term occurs. This uses the same support-intersection method as [the channel's follow-up on odd binary queries](https://app.slack.com/archives/C0CR5PHT4LR/p1796898672471539), on a different test space.

**Boundary and next test.** This result compares finite étale Artin covers, with an identified reference lift and coefficient labels. The inverse-square rate concerns unmarked classes, not recoverability from a full marked prime-word functor. The next test is to identify which actual analytic Habiro charts preserve the invariant $b-u y$ and which supply enough marking to see the fused fibres. A shared finite étale Galois refinement supplies markings but does not answer that question on an unrefined chart.
