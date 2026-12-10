# The integral Pollock shell has a rigid lower edge

Use [the integer shell identity](https://github.com/eliottcassidy2000/math/commit/1305534e2a64a8d7a72c6ab6a5703c89ad16390d) for positive legs of product \(m^3\). Write their offsets \(x,y,z\) from \(m\), sum \(s=x+y+z>0\), and squared-norm deficit \(L=a^2+b^2+c^2-3m^2\). Then \(L=4ms+s^2+2xyz/m\).

Fix a positive integer \(s\). As \(m\to\infty\), the sharp lower edge in that sum layer is
\[
 L\ \ge\ 4ms-\frac{4}{3\sqrt3}s^{3/2}\sqrt m+\frac{13}{9}s^2-O_s(m^{-1/2}).
\]
It is attained up to \(O_s(m^{-1/2})\) for infinitely many \(m\). More rigidly, for each fixed \(C\), **every** sufficiently large solution below \(4ms-\frac{4}{3\sqrt3}s^{3/2}\sqrt m+C\) has, after permuting offsets, the exact form
\[
 (x,y,z)=(-u,b,c),\qquad m=\frac{3u^2}{4s}+u,\qquad
 b+c=u+s,\qquad (b-c)^2=s^2+\frac{2su}{3}.
\]
For the unrestricted first shell, use \(s=1\): when \(L\le4m+O(\sqrt m)\), the identity \(L=2ms+x^2+y^2+z^2\) bounds \(s\), and the product term is \(O(\sqrt m)\). The shell identity then forces \(s=1\). At \(s=1\) the edge sequence is parametrized by odd integers \(v\ge3\): \(u=3(v^2-1)/2,\ b,c=(u+1\pm v)/2\). The coefficient of \(\sqrt m\) is not captured by the symmetric geometrical progression example at \(L=4m+1\).

## Proof of the rigidity

First, throughout the proposed edge range \(L=4ms+O_s(\sqrt m)\): the upper bound gives \(x^2+y^2+z^2=O_s(m)\), and the shell identity supplies the lower bound of this rough size. Put \(Q=L-2ms\), so \(Q=2ms+O_s(\sqrt m)\). Under the stronger upper bound in the theorem, \(xyz\) is negative and
\[
 -xyz\ge \frac{2}{3\sqrt3}s^{3/2}m^{3/2}-O_{s,C}(m).
\]
Exactly one offset is negative, say \(x=-u\), \(y=b,c=z>0\); then \(b+c=u+s\). For fixed \(Q\), the maximum allowed \(u_*\) solves \(2Q=3u_*^2+2su_*+s^2\) by \((b-c)^2\ge0\). At \(u_*\) the product \(ubc\) is \(u_*(u_*+s)^2/4=\frac{2}{3\sqrt3}s^{3/2}m^{3/2}+O_s(m)\). For other \(u\) it is \(u(2u^2+2su+s^2-Q)/2\), increasing where \(bc\ge0\). Rescaling by \(\sqrt m\) yields a strictly increasing cubic on the limiting positive-product interval, so the near-maximal product forces \(u/u_*\to1\). There the derivative is \(\asymp_s m\), hence \(u_*-u=O_{s,C}(1)\). In particular \(u=2\sqrt{ms/3}+O_{s,C}(1)\).

Now the discrete contact forces much more than the real inequality. Put \(t=m-u\) for the smallest leg. The exact product equation gives
\[
 bc=u^2-su-st+u^3/t.
\]
Thus \(d=u^3/t\) is an integer divisor of \(u^3\). The preceding estimate implies \(d=(4s/3)u+O_{s,C}(1)\). Set the bounded integer \(j=3d-4su\). Since \(d\mid u^3\), also \(d\mid j^3\). But \(d\to\infty\), so eventually \(j=0\). This forces \(t=3u^2/(4s)\), hence \(bc=u^2/4+su/3\) and the displayed discriminant. The shell identity becomes \(L=4ms+s^2-2su/3\). Solving the quadratic equation for \(u\) yields
\[
 u=2\sqrt{ms/3}-2s/3+O_s(m^{-1/2}),
\]
which proves the \(13s^2/9\) edge constant. Any triple above the edge window with, for example, \(C=13s^2/9+1\) already satisfies the desired lower bound, so no other cases remain. At \(s=1\), the odd-\(v\) formula gives \(u\) divisible by 12, so \(m,b,c\) are integral, strictly positive legs result, and the exact product and norm identities verify the family. Multiplying those legs and \(m\) by \(s\) gives infinitely many edge solutions for every fixed \(s\).

## The restricted Frobenius bank still has the full lower bound at subgroup size at least five

[The affine bank calculation](https://github.com/eliottcassidy2000/math/commit/696864f2ae751f26f9b4c9ca64db06e5bb661d59) gives an optimal lower bound over all calibration residues, but leaves open whether removing \(0,1\) can evade that lower bound. For subgroup size \(h\ge5\) it cannot, even though the actual cross-ratio is restricted to \(\mathbf F_p\setminus\{0,1\}\).

Indeed any two distinct shift queries leave precisely \(\binom{h-1}{2}\) unresolved pairs over the field, by the two-ratio calculation at \(0,1\). Unresolved pairs form disjoint complete graphs, one per equal two-read transcript. Removing \(b\) forbidden candidate vertices can kill all unresolved pairs only if there were at most \(\binom{b+1}{2}\) such pairs: in a clique where \(b_i\) vertices are removed at most one remains, so there were at most \(\binom{b_i+1}{2}\) edges, and sum over cliques. Thus for \(b=2\) and \(h\ge5\) at least one collision survives for every pair of shifts. Repeated reads cannot avoid this: a single fixed shift has at most \(1+(p-1)/h<p-2\) distinct reports. Consequently any bank on genuine normalized candidates correcting \(e\) errors and \(f\) erasures has length at least \(2e+f+3\). The full-field construction of that length, when it exists, is therefore optimal for the restricted problem too.


The same lower bound holds for \(h=4,\ p>5\). There are exactly three unresolved edges after two distinct shifts. If deleting two candidates killed all three edges, they would have to form a single triangle (by equality in the clique argument). Normalize the query shifts to \(0,1\). Reflection \(x\mapsto1-x\) preserves the collision partition (it exchanges the two queries and multiplies both coordinates by \(-1\in H\)), so it fixes the unique triangle setwise. The triangle therefore contains the fixed point \(1/2\), and another point must be one of \(-1/2,\pm i/2\) where \(i^2=-1\). The candidate \(-1/2\) requires \(3\in H\), so \(p\mid3^4-1=80\). The candidates \(\pm i/2\) require \(2\mp i\in H=\{\pm1,\pm i\}\); checking the four possibilities likewise forces \(p=2\) or 5. Thus at \(p>5\) the unresolved pairs after two shifts in fact form three disjoint edges, not a triangle. Removing two candidates is insufficient.
