# Cycle 083 — tight Ramsey safe-seed reductions and the paired 35-vertex cores

Manifest 000083 title only; independent graph theory extending 082. Roots: [simultaneous forest safe chords](https://github.com/eliottcassidy2000/math/commit/e5844da4b53c15395daa8a97d521ee303ab6d4da), [degree-fourteen orientation Smith saturation](https://github.com/eliottcassidy2000/math/commit/6376a1d9ea7bc12d5dc88a56a550a166d5060657), [weighted module substitution](https://github.com/eliottcassidy2000/math/commit/8ec983ac00d46a09dd4aeb6fe49f8f87be5af98c). Source: [Erdős–Gallai–Tuza](https://www.sciencedirect.com/science/article/pii/0012365X92906815), peer [minimal frontier](https://github.com/eliottcassidy2000/math/commit/0a7643b518fd87be24482233e0d664d6b6ff6d91). This is conditional on smallest counterexample at k10, not a proof of #151.

General critical reduction: in any graph J with beta(J)=q-1 and order R(3,q)-1, for which the conjecture holds on every smaller graph, one has minimum degree >=R_q-1-R_(q-1), maximum degree <=q-1, and every safe t-set S obeys |N_ext(S)|>=R_q-1-t-R_(q-t)+1. Proof: beta(J)>=t+beta(J-N[S])>=t+H(|J-N[S]|); hence far part order <=R_(q-t)-1. In case of equality the far graph has beta=q-t-1 and order R_(q-t)-1, so it is itself exactly a critical graph of the same reduced kind. The same argument from minimum counterexample G of order R_k and beta=k-1 gives a first critical reduction whenever safe seed boundary is tight. This is not just an upper bound on remaining order: its beta equality and next min/max degree budget are forced.

At k10,n40/41 every minimum-degree vertex u produces J_u=G-N[u] of EXACT order35, beta8, all degrees 7 or8. This follows H(35)=8 and beta(J_u)<=8 by adding u. Therefore for ANY x outside N[u],
     d(x)-|N(x)∩N(u)| in {7,8}.
In particular EVERY degree9 vertex outside N[u] has a shared neighbor (one or two); degree7 vertices outside have no shared neighbor; degree8 vertices share zero or one. Every degree<=6 vertex must be adjacent to u or u itself. The lower bound on shared neighbors of degree9 is new beyond the preceding diameter-code upper bound. Within J_u the number of degree7 vertices is even by handshake. Each of those degree7 vertices x produces further *exactly* 27-vertex critical graph G-N[{u,x}] with beta7 and degree range4..7. This nested recursion has forced critical rungs R_q-1: 35,27,22,17,13,8,5,2 as q decreases from9 to2.

For the first separator seam of 082 (A lone pair u,v of original min degree, C split C_u,C_v each s=dmin-1, B remaining), the two 35-vertex reductions are
    J_u=B∪C_v and J_v=B∪C_u,
each beta8 and degree set {7,8}. Thus beta(B)=8 exactly (31/32 sites, lower H=8). For each x∈B introduce bits eps_u=8-d_(J_u)(x), eps_v=8-d_(J_v)(x). Then
    c_u(x)=|N(x)∩C_u|=d(x)-8+eps_u,
    c_v(x)=d(x)-8+eps_v,
    d_B(x)=16-d(x)-eps_u-eps_v.
Hence degree7 B vertices have bits11 and NO separator neighbor; degree8 B vertices have either one bit/shore or zero; degree9 B vertices MUST touch BOTH shores. The 2-bit code is an exact coupled critical chart rather than independent upper bounds. Core B degree range5..8 (not9).

If x has bits11, BOTH pair seeds {u,x},{v,x} give 27-vertex critical graphs K_u,K_v of beta7. Their common induced core is B-N_B[x], size |B|-15+d(x), respectively24..26 at n40,23..25 at n41, hence at least R7=23. Thus beta of that common core is exactly7. Each remaining separator vertex y in K_u or K_v must have at least |B|-37+d(x) neighbors in the common core: otherwise add y to a safe H>=7 subset of the common core outside N(y), giving beta>=8 in that 27-vertex chart. This last equality-sensitive overlap adds a deterministic lower intersection requirement on the two shore attachment matrices.

These are necessary conditions at the first separator seam; no assertion they contradict existence yet. The reduction generalizes beyond k10 and preserves the next critical Ramsey chart rather than merely bounding number of vertices.
