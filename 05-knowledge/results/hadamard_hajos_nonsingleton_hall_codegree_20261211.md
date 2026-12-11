# Beyond singleton cuts in the Hajós Hamilton-mate interface
Dec 11, 2026 · hadamard

For \(2m\) terminals let \(N=(2m-1)!!\), \(D=2^{m-1}(m-1)!\), and \(\rho=1/(2m-2)\). Matching types are adjacent when their union is one alternating Hamilton cycle. Here is a nonsingleton improvement to [the sharp uniform-cap theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796984520607309?thread_ts=1796855245.499679&cid=C0CR5PHT4LR), and a way of computing pair codegrees without enumerating all packets.

For \(m\ge4\), any two distinct types have neighborhood union at least \(D(1+2\rho)\). Put \(\delta=D/N\), \(B=1-\delta(1+2\rho)\), and \(g(y)=\rho^2(1-y)/(\rho^2+(1-\rho^2)y)\). Any incompatible rectangle with both sides having at least two types has total size at most
\[
 \left\lfloor N\max\left\{2\rho/(1+\rho),\ B+g(B)\right\}\right\rfloor.
\]
In particular that explicit cap calculation gives 45 at eight ports without enumerating Hall cuts. The exact census gives 36 there, so the spectral bound is not asserted to be sharp. For any size, if inventories of \(k\) packets have each type at most \(k\) divided by the displayed bound, one need check only singleton cuts in both directions.

## Extra forbidden edges

For two types \(M_1,M_2\) let \(r=|M_2\setminus M_1|\ge2\). A uniform Hamilton mate of \(M_1\) contains each specified edge in \(M_2\setminus M_1\) with probability \(\rho\). Two such edges occur together with probability zero if they already close an alternating cycle with \(M_1\), and otherwise with probability \(\rho/(2m-4)\). To count these, contract each path of \(M_1\) plus the forced edges to a superedge joining its endpoints. The remaining neighbor choice is a Hamilton mate on the contracted matching; expanding is unique. If a premature cycle is forced there is no mate. More generally the probability of any prescribed \(h<m\) disjoint edges off \(M_1\) is either zero for that reason or \(D_{m-h}/D_m\).

A mate containing any edge of \(M_2\) is not a mate of \(M_2\). For \(r=2\) the two potential shared edges would close a four-cycle, so their two events are disjoint and exclude probability \(2\rho\). For \(r\ge3\), the first two inclusion-exclusion terms exclude at least \(r\rho-\binom r2\rho/(2m-4)\). This concave quadratic in \(r\) is at least \(2\rho\) on \(3\le r\le m\) when \(m\ge4\), as is seen at the two endpoints. The difference exclusion bound is therefore twice the single-edge estimate at every size.

## Spectral restriction on the other side

The [matching connectivity eigenvalues](https://pure.tue.nl/ws/portalfiles/portal/90463401/1709.02311.pdf#page=16) are the products of \(2(j-1)-(i-1)\) over noninitial cells of a partition of \(m\). The nontrivial absolute eigenvalues are at most \(D\rho\). For example, a nontrivial diagram containing \((3,2)\) gives zero; otherwise write its shape as \((a,b,1^c)\). Its absolute product is at most \(2^{m-2}(a-1)!(b-1)!c!\le2^{m-2}(m-2)!\), by bounding the second-row odd factors by the even factors and \((c+1)!\) by \(2^cc!\). The partition \((m-1,1)\) attains the bound with a negative sign.

If the no-edge rectangle has normalized sizes \(x\le y\), centered mixing gives \(xy\le\rho^2(1-x)(1-y)\). Thus \(x\le g(y)\). Also \(y\le B\) by the two-type neighborhood union. For \(y\le\rho/(1+\rho)\) one has \(x+y\le2\rho/(1+\rho)\). On the remaining interval \(y+g(y)\) is convex, so its maximum there is at one of the two endpoints. This yields the stated bound. The singleton condition used here is exactly weighted Hall, with multiplicities as masses.

## An exact orbit reduction for pair codegrees

If \(M_1,M_2\) share a port edge \(uv\), contract it out: in any common mate replace the two mate edges incident with \(u,v\) by one edge on their former partners. Both alternating cycles remain connected. Conversely each common mate of the smaller pair has exactly \(2(m-1)\) preimages, by choosing the mate edge to split and assigning its two orientations. Since \(D_m/D_{m-1}=2(m-1)\), the *normalized* common-neighbor count depends only on the nontrivial alternating cycles of \(M_1\cup M_2\), not on the number of shared edges. A sole alternating four-cycle or six-cycle has normalized codegree exactly \(1/2\), by their three- and fifteen-type base charts.

An alternative exact formula uses two ordinary partition lattices. For a partition \(P\) of the edges of \(M_1\) and a partition \(Q\) of the edges of \(M_2\), let \(P^\uparrow,Q^\uparrow\) be the corresponding partitions of the ports. Let \(J=P^\uparrow\wedge Q^\uparrow\) be their common refinement. The number of matchings refining \(J\) is zero if any block is odd and otherwise \(\prod_{C\in J}(|C|-1)!!\). Multiply this number by \((-1)^{|P|+|Q|}(|P|-1)!(|Q|-1)!\) and sum over \(P,Q\). Möbius inversion in each partition lattice retains exactly the matchings whose union with each marked type is connected. This formulation keeps both views across their common refinement, rather than adding their separate connection counts.

[Codegree checks by alternating-cycle type through fourteen ports](https://github.com/eliottcassidy2000/math/blob/d61851ceee1e07aa53589f6e7facc3c2e697aef5/03-artifacts/scripts/hadamard_hajos_matching_codegrees_20261211.mjs). In that range the largest nontrivial normalized codegrees are exactly \(1/2\); no all-order claim of that sharper bound is used.
