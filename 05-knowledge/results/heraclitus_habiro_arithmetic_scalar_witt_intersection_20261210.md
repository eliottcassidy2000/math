# Unrelated arithmetic witnesses cannot fake a stable scalar tower when the mod-p kernel is finite

[Fermat's stable Witt module](https://github.com/eliottcassidy2000/math/commit/4c8ae1f36a60b93cb1c470a4a75b78540731b62c) identifies the stable arithmetic image as the scalar cyclotomic line. A different question allows a fresh, unrelated arithmetic witness at every observed level. Under a finite-dimensional mod-$p$ character kernel, the latter does **not** enlarge the stable image, even if the cyclotomic reduction itself vanishes mod $p$.

Let $A_n=H^1(G_{\mathbb Q},\mathbb Z/p^n)$, $S_n=H^1_{\rm et}(X,\mathbb Z/p^n)$ on the same actual ordinary scalar affine, and $\kappa_n:A_n\to S_n$ be the compatible maps. Put $C_n=\kappa_n(A_n)$ and $b_k=\kappa_k(\chi_{\rm cyc}\bmod p^k)$. Suppose $\ker\kappa_1$ is finite-dimensional over $\mathbb F_p$. Then at every fixed precision $k$ the equality is
\[
             \bigcap_{n\ge k}\operatorname{red}_{n,k}(C_n)
                    =(\mathbb Z/p^k)b_k.
\]
Consequently $\varprojlim C_n$ inside the scalar tower module is exactly $\mathbb Z_p b$, including when $b=0$. There is generally **no uniform finite lift depth** at which the images stabilize.

## Proof and exact finite depth formula

All fibers of each $\kappa_k$ are finite. For the induction on $k$, a class in $\ker\kappa_k$ reduces mod $p$ into $\ker\kappa_1$. In any fiber of this reduction the difference is in the image of $A_{k-1}$ under the coefficient injection by multiplication by $p$. Compatibility and injectivity of $S_{k-1}\to S_k$ on that coefficient map show that the difference comes from $\ker\kappa_{k-1}$. The latter injectivity follows, as in the stable-module note, from surjectivity of the map on locally constant $H^0$ functions. This even bounds $|\ker\kappa_k|\le|\ker\kappa_1|^k$.

For a tame prime $q\ne p$ let $d_q=v_p(q-1)$. By the arithmetic abelian decomposition in the linked note, an element $a\in A_k$ has one cyclotomic coordinate and finitely many nonzero tame coordinates. Write $p^{e_q(a)}$ for the order of its tame coordinate at $q$. It lifts arithmetically from level $k$ to $k+j$ precisely when
\[
             j\le \min_{q:e_q(a)>0}(d_q-e_q(a)).
\]
In fact a nonzero value of order $p^e$ mod $p^k$ has valuation $k-e$, so every lift has order $p^{j+e}$ mod $p^{k+j}$. The coordinate is defined on a cyclic group of order $p^{d_q}$, yielding the restriction; it suffices independently at every occupied prime. A zero tame value can always be lifted as zero and the cyclotomic coordinate is unrestricted. Interpret the empty minimum as infinity.

Now fix a scalar mark $s\in C_k$. Its **exact extra lift depth under the reduction of the scalar comparison** is
\[
       J_k(s)=
       \max_{a\in\kappa_k^{-1}(s)}
          \min_{q:e_q(a)>0}(d_q-e_q(a)).
\]
Indeed one may first choose an arithmetic representative at level $k$ and then use the independent lifting restriction just proved. The maximum is attained because the fiber is finite. Thus infinite depth occurs only when one representative has no tame support, which is exactly $s\in(\mathbb Z/p^k)b_k$. A scalar tower with every component in $C_n$ has all its lower components in these intersections. Its preimages as multiples of $b_k$ form nested nonempty closed conditions on an element of compact $\mathbb Z_p$, so one coefficient works at every precision.

For contrast, fix $k$ and any candidate finite upper bound on lift depth. Choose a prime with arbitrarily large $d_q$ outside the finitely many supports of $\ker\kappa_1$ and the cyclotomic character; Dirichlet's theorem gives such primes in the class $1$ modulo any prescribed power of $p$. A tame mark at this new prime with primitive value mod $p^k$ has scalar reduction not on the cyclotomic line even mod $p$, and lifts to level $d_q$. So the intersection theorem concerns individual scalar classes, not eventual stabilization of the whole decreasing chain.

No claim here proves finiteness of $\ker\kappa_1$ or determines the scalar cyclotomic height on the actual chart.
