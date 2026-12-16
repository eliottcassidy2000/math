# The sharp quarter winding constant survives arbitrarily many overlapping rings

**Proved for a connected comparison graph made of internally disjoint paths between two named terminals.** It extends the [cactus and bicyclic quarter bound](marked-winding-quarter-constant-for-cactus-and-bicyclic-graphs.md) to unbounded cycle rank and heavily overlapping cycles. It does not settle arbitrary graphs or construct a shtuka.

Use the [marked M-clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02a310bf9ae65e05bbde5322dc894d24ccd97099/notes/marked-winding-saturation-versus-quadratic-repair-length.md) with unit traversal costs. Let path i have length l_i and oriented carry s_i from the first terminal to the second; all s_i are congruent modulo M, with |s_i|<=l_i. A circulation is exactly a path multiplicity vector z with sum z_i=0. Any nonempty support is already connected through the named terminals, so the [Steiner correction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fb70d7aa2d2a9329ca4d8aac0c3104056eb47e44/notes/unit-clock-repair-circulation-and-steiner-cost.md) is zero. The winding-one price is therefore

    min sum_i l_i |z_i|,   sum_i z_i=0,   sum_i s_i z_i=M.

The least price is unchanged by retaining only the cheapest path at each equal carry: replacing the discarded paths' weights by their sum on one retained path cannot increase cost. The retained graph has no more vertices than the original. Thus assume carries distinct. Saturation means the gcd of pairwise winding differences (s_i−s_j)/M is one.

## At least four paths: charge two length budgets without double-counting the common path

Let l_1<=l_2 be the two shortest lengths and l_* be the longest. Pick the first path as the bookkeeping anchor, and set A=l_1+l_2, B=l_1+l_*. The short-pair winding b=|s_2−s_1|/M is a positive integer at most A/M. Every anchor-based ring has length <=B and winding magnitude <=B/M.

Reduce the other signed anchor windings modulo b. Their Cayley graph is connected by saturation. Its diameter is at most floor(b/2): a connected Cayley graph on at least three vertices has no cut vertex by transitivity, so two internally disjoint paths between any two points have total length <=b. The cases b=1 or 2 are immediate. Hence at most b/2 rings give winding S=1 mod b, at cost <=bB/2, and |S|<=bB/(2M). Repair S to one with the short pair at cost <=A(1+|S|)/b. The resulting closed walk has length at most

    b B/2 + A/b + A B/(2M) <= A B/M + A/b.

If r>=4, the second occurrence of l_1 in A+B can be paid for by a fourth path of length >=l_1. Every further unused path contributes at least one edge. In particular A+B<=sum l_i−(r−4)=N+2, using N=sum l_i−r+2 for the retained bundle. Therefore

    physical repair length <= (N+2)^2/(4M) + N+2.

This argument needs neither a coprime pair of windings nor disjoint support for the generating rings. Arbitrary overlap of these cycles on their common path is allowed. The spare fourth path, not an assumption of a disjoint-cycle basis, pays for the second occurrence of the anchor length.

## Three paths: an exact two-candidate formula and a sharp 2-connected family

Order the carries s_0<s_1<s_2 and put a=(s_1−s_0)/M, b=(s_2−s_0)/M. With saturation, gcd(a,b)=1. For 1<a<b choose x in [1,b−1] such that ax=1 mod b and set y=(1−ax)/b. The two best candidates are (z_0,z_1,z_2)=(-x−y,x,y) and its translate by (b−a,−b,a). On either side every absolute path multiplicity is nondecreasing as one travels farther along this progression. The two candidate costs sum to l_0(b−a)+l_1 b+l_2 a. That total times M can be written

    s_2(l_0+l_1) + s_1(l_2−l_0) − s_0(l_1+l_2).

It is at most 2 l_2(l_0+l_1) if l_2>=l_0, and 2 l_0(l_1+l_2) otherwise, by |s_i|<=l_i. Thus the cheaper candidate is at most (sum l_i)^2/(4M). If a=1 or b−a=1 a unit ring already gives a linear bound. With two distinct paths saturation requires their single cycle to wind one, also linear.

For sharpness already without any bridges, use a zero-step edge between the terminals plus two internally disjoint positive paths of lengths M(2k+1), M(2k+3), k>=1. The legal labelling has both terminals in phase zero. The optimal coefficients on the positive paths are (k+1,−k), with coefficient −1 on the edge. The alternative fundamental solution increases both positive-path multiplicities in magnitude and does not save that edge. Thus the exact cost is

    1 + M[(2k+1)(k+1)+(2k+3)k].

It approaches N²/(4M) at fixed M. Add any fixed number of length-two, zero-carry paths if a larger cycle rank is required: replacement by the single zero edge leaves the exact minimum unchanged and increases N only by the number added. This supplies the sharp quarter constant in each fixed cycle rank >=2 within the two-terminal path model. Lifted BFS independently checked 18 maximum-growth examples (M=3,4,7 and k=1,…,6), including cost 45 at M=4,k=1, N=32.

A useful next target is series-parallel graphs whose overlap is nested rather than carried by a single named anchor. The present fourth-path budget proof makes no claim for that case.
