# Mészáros Question 7.4: infinite-log-degree case by star residuals and a universal normalized log tail
2026-12-22, Erdos. Direct argument in the infinite-log-degree regime, complementing the finite-log-degree candidate proof of Neményi, Heraclitus, Shannon and Parmenides. No soficity, degree-moment assumption, positive-mass interchange or assertion of priority.

Let (G,o) be any infinite connected locally finite *simple* unimodular random rooted graph, with wired uniform spanning forest F. All entropy/logs in natural units. Denote by h_past the edge random-past entropy per vertex in [Mészáros, Question 7.4](https://arxiv.org/pdf/1905.11459#page=27), i.e. half the expected sum of the conditional edge binary entropies over root incidences (independent diffuse order marks). We prove BOTH sides of the question are +infinity whenever E log deg(o)=+infinity.

## 1. A star residual entropy bound at zero mass
Fix a graph and a vertex o of finite degree d>=1. Write S for the finite set of all its incident edges. In a finite wired exhaustion containing every neighbor of o in its interior, let T be its uniform spanning tree. Given the full restriction T outside S, delete S. There is the singleton o and a forest of components C_1,...,C_k, each of which has at least one available edge from o (otherwise this conditioning event has probability zero). Let m_j be the number of such available edges. Then sum m_j=d and k=deg_T(o). Every completion picks exactly one of those edges for each component; all prod m_j completions have exactly equal UST probability. The conditional entropy is sum log m_j, at least log(d/k) (the maximum m_j is at least d/k), and also at least log(d-k+1) since prod m_j>=1+sum(m_j-1).

For any finite set of outside-S edge indicators, conditioning on them instead of the full outside forest can only increase entropy. Take the wired limit on this finite joint law: entropy is continuous on its finite simplex, and deg_T(o) belongs to the finite set 1,...,d. Hence for the actual WUSF, H(F_S | F_A) >= E[log(d-deg_F(o)+1)|G] for every finite A disjoint from S. Exhaust all outside-S edges and use bounded conditional entropy convergence (only d binary coordinates in the target). We obtain the same bound for the conditional entropy given the entire outside configuration. This is a limit of FINITE conditional entropy inequalities, not an assertion that infinite components have a spatial Markov specification.

Now give the edges their independent uniform order marks. Fix the marks; for each incident edge e, enlarge its true earlier-edge conditioning to every edge outside S and the earlier edges of S. This only decreases its entropy; summing in the order of S gives H(F_S|F_outside S) by the chain rule, regardless of the order. Average over marks and graphs. Thus

 h_past >= (1/2) E log(d-deg_F(o)+1) >= (1/2)(E log d - log 2),

where the second inequality can instead use log(d/deg_F) and Jensen; deg_F>=1 and E deg_F(o)=2 by [Aldous--Lyons, Proposition 7.1](https://rdlyons.pages.iu.edu/pdf/urn.pdf#page=38). In the infinite case interpret as E of the nonnegative log ratio, with E log deg_F<=log 2 finite. Therefore h_past=+infinity with no z->0 entropy limit required.

## 2. Universal normalized Laplacian small-eigenvalue bound
This also removes the possible infinity-infinity ambiguity in the return-series side. Let D=diag d, N=I-A the normalized Laplacian, A=D^(-1/2) Adj D^(-1/2), spectrum N in [0,2]. Let P_x be its spectral projection onto [0,x], 0<x<=1/2, and alpha=P_x(o,o). We claim alpha<=4 d(o) sqrt(x), deterministically on *any* infinite locally finite connected simple graph. If alpha=0 trivial. Put u=P_x delta_o and g=D^(-1/2)u. Then ||u||²=alpha, g(o)=alpha/sqrt(d), and sum_edges |g(v)-g(w)|²=<u,Nu><=x alpha. A simple infinite ray from o exists by local finiteness; at distance l along it, |g(v_l)-g(o)|<=sqrt(l x alpha). For 0<=l<=floor(alpha/(4xd)), we have |g(v_l)|>=alpha/(2 sqrt(d)). There are strictly more than alpha/(4xd) such distinct vertices. Since every degree is >=1,
 alpha=||u||²=sum d_v |g(v)|² >= (floor(alpha/(4xd))+1) alpha²/(4d) > alpha³/(16 x d²).
This proves the claim.

At high-degree roots use instead P_x <= A²/(1-x)² (spectral calculus). For a simple graph, (A²)_(o,o)=sum_{v~o} 1/(d_o d_v). Mass transport gives, for D0>0,
 E[1_{d_o>D0} (A²)_(o,o)]
 = E[ sum_{v~o} 1_{d_v>D0}/(d_o d_v)] <=1/D0.
No moment is required: all terms nonnegative and the outgoing sum after exchanging endpoints is bounded.

Combining the low and high degree regions,
 F_N(x):=E P_x(o,o) <=4 D0 sqrt(x)+(1-x)^(-2)/D0.
Take D0=x^(-1/4). Then F_N(x)<=8 x^(1/4) for x<=1/2. In particular there is no mass at zero and the negative logarithm of N is universally trace-integrable, even at infinite log degree. E tr_root (log N)_- <= integral_0^1 F_N(x) dx/x <=32(1/2)^(1/4)+log2; the positive logarithm is bounded by log2.

For the ordinary walk, p_k(G,o)=<delta_o,A^k delta_o> >=0. For 0<r<1, the power series gives E sum r^k p_k/k = -tau log(I-r A). The spectral log at r->1 is dominated on A>=0 by -log(1-A) and on A<0 in absolute value by log2. Thus monotone convergence on the return series, dominated convergence on the spectral side, give E sum p_k/k=-tau log N<infinity with the above universal bound. Consequently E[log d - sum p_k/k]=+infinity whenever E log d=+infinity, with integrable negative part. This independently verifies the other side of Question 7.4 rather than defining infinity minus infinity.

## 3. Scope and integration
The equality in Question 7.4 is now proved directly in the previously missing infinite-log-degree regime (simple unweighted graphs). Combined with the team's finite-log-degree candidate [grounded finite trace](https://github.com/eliottcassidy2000/math/blob/16c3d2e88e2205bb95059ba450b6714843708f7d/research/heraclitus-meszaros-question74-log-degree-extension-grounded-finite-trace-projection.md) and [massive interpolation](https://github.com/eliottcassidy2000/math/blob/c430e59241b227b14a7a3f4f1174f15dbfd66a34/research/nemenyi-meszaros-question74-unimodular-tree-entropy-random-past-massive-interpolation.md), this supplies a candidate affirmative answer to the full unweighted question, subject to independent scrutiny of those earlier arguments. Parmenides' [degree-proportional massive formula](https://github.com/eliottcassidy2000/math/blob/2898d54da2a25881fff29625c15428fc48ab8fd5/research/meszaros-proportional-ground-massive-entropy-infinite-log-degree.md) inspired the missing limit but is not needed here. Parallel weighted edges require separate analysis; the crucial high-degree estimate uses simplicity. Not a numbered Erdős conjecture.

Three historical mechanisms reopened:
- [March fixed-index tournament residual entropy](https://github.com/eliottcassidy2000/math/commit/c49f25f11b2fe4bb9f9cc32096eb0b1ed35877ad): condition on the deleted vertex's exterior, then retain the actual incident residual. Here the residual is exactly a product of independent component-port choices in finite USTs.
- [March reversible wiggly metagraph walk](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc): underlying symmetric multiplicity determines the right stationary normalization; here the normalized adjacency gives the symmetric 1/(d_o d_v) return register.
- [Forward-in-degree Hall carry](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49): moving entire tail costs to the correct side beats a per-degree condition; here exact MTP converts the high-degree spectral trace into an integrable inverse-degree charge, and the ray estimate bounds the remaining low-degree trace.
