# Complete odd tournament arc-connectivity radius, all parameter regimes

Circular pass 087 (000045 manifest only; independent tournament metagraph and flow geometry, source methods excluded).

For n=2k+1 with k>=1, let R(k,lambda) be the maximum nearest-regular Hamming distance over lambda-arc-connected tournaments, 0<=lambda<=k. We close the intervening regime of the [low-connectivity ladder](https://github.com/eliottcassidy2000/math/commit/0083ca4df18121793ad04110df9226e81a16d4a9) and [penultimate endpoint](https://github.com/eliottcassidy2000/math/commit/a79e9fc4a08df562ee0460b85bb0f6d24b630a04).

**Exact theorem.**
- For 0<=lambda<=floor(k/2): R=k(k+1)/2-lambda (prior theorem).
- For ceil(k/2)<=lambda<=k:
  R=(k-lambda) max(k, floor((4lambda+2)/3)).
The overlap at even k agrees. Thus after the half-connectivity boundary, a two-shore plateau coefficient k is replaced at roughly lambda=3k/4 by the three-shore coefficient floor((4lambda+2)/3). The answer at lambda=k is zero. For example k=20 and lambda=10,...,20 the exact distances are 200,180,160,140,120,100,88,69,48,26,0.

**Upper for the high regime.** Write q=k-lambda, assume q>=1 (otherwise trivial). In the direct transport min-cut theorem, let A,C be disjoint positive and negative score subsets, a=|A|,c=|C|,s=a+c, m=e(A,C); let U=sum_(A)(score-k), V=sum_(C)(k-score). The cut value is U+V-m. Since all deviations lie in [-q,q] and sum to zero,
U<=q min(a,n-a), V<=q min(c,n-c).
The physical arc counts also give
U<=a(k+1/2-s+a/2)+m,
V<=c(k+1/2-s+c/2)+m
(expand outdegree of the first and indegree of the second, allowing every favorable B-edge).
Set s0=floor((4lambda+2)/3), S=max(k,s0). By converse assume a>=c. If a>=k+1, the second physical bound plus U<=q(n-a) yields U+V-m<=q(n-a)+c(k+1/2-a-c/2)<=kq. Otherwise a,c<=k and the cut value is at most
sq - max(0,F(a),F(c)), F(x)=x(s-lambda-1/2-x/2).
If s<=S we are done. If s>S, the smaller c lies in [s-k,floor(s/2)]. Since F is concave its minimum on this interval is at an endpoint. At u=s-k, F(u)=u(q+(u-1)/2)>=q(s-S). At t=floor(s/2) we likewise show F(t)>=q(s-S).

For the base s=S+1, if S=s0>=k, direct reduction of lambda mod3 gives the bracket s-lambda-1/2-t/2 equal to 1/2 or 1; hence the integer F(t)>=ceil(t/2)>=q. The last inequality follows from 4lambda+2>=3k, i.e. 4q<=k+2, and t>=floor((k+1)/2). If S=k>s0, q>=ceil(k/4) and F(t)=t(q+1/2-t/2), t=floor((k+1)/2); for q=ceil(k/4) the inequality F>=q follows immediately from the four residues of k mod4, and thereafter F increases by t>=1 per unit q. For subsequent s, if t stays constant F increases by t>=q (as q<=floor(k/2)); if t increases by one F increases by s-lambda>=q. This proves the desired bound by induction. Therefore every cut value <=qS.

**Two constructions, both actual tournaments.** A binary interface with arbitrary allowed row sums has balanced column sums by assigning consecutive ones around a cyclic column list, starting each row where the previous ends. Two balanced integer lists can be added with a balanced result by arranging high entries oppositely; a third balanced list, e.g. nearly regular internal tournament scores, can similarly be aligned. Independent row and column permutations on each interface allow simultaneous use on the incident shores.

1. For coefficient k, take A size k, B size k+1 and C empty. Nearly regular internal A scores, and choose each outgoing A→B row count to make total score k+q. These counts lie in [0,b] since q<=floor(k/2). Balance the incoming column counts to B, then add nearly regular internal B scores oppositely sorted. B's aggregate mean is k-kq/(k+1), so all B scores lie in the allowed integer interval [k-q,k+q]. The marked A cut obtains kq.
2. For coefficient s0, take a=ceil(s0/2), c=floor(s0/2), b=n-s0, orient every C→A. Choose nearly regular internal A,C, and make every A score k+q, every C indegree k+q by the row-count interfaces A→B and B→C. Feasibility follows from s0-floor((c-1)/2)=lambda+1 (check the three residues of lambda mod3), giving b>=k+q-floor((c-1)/2); the same bound holds for A. Their other two interface counts stay nonnegative. Balance outgoing contributions at B by opposite column sorting, then align its nearly regular internal scores. Its mean is k+q(c-a)/b, within the permitted interval. Mark A,C: no A→C arc, hence the cut achieves s0 q. Here only use this construction when s0>=k and q>=1, so the indicated blocks are nonempty and b>0.

Every tournament of min semidegree lambda>=ceil(k/2) is indeed lambda-arc-connected: on the smaller side of any cut t<=k, each crossing direction at least t lambda-binom(t,2), whose concave minimum on [1,k] is at least lambda. Thus these constructions satisfy the exact physical connectivity class. Combined, they attain q max(k,s0).

As an independent finite test, enumerate all partition sizes (a,b,c), and for each number z of bad arcs C→A in [0,ac] solve the two interval constraints for x=B→A,y=C→B: A and C aggregate degree bounds give intervals in x+z,y+z, and B gives a bounds interval for x-y. Raise only the required lower endpoint to satisfy the difference bound. Minimize x+y+z and use the exact ordered-partition deficit. Balanced-interface argument above makes aggregate feasibility sufficient. This reproduced the formula on every high-regime parameter 2<=k<=20, including the high-connectivity endpoint. The proof itself is symbolic, not dependent on the enumeration.

Archive roots: [marked path comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md), [rooted size-change and modular block shuffles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md), [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md). The exact two-shore to three-shore change is an unambiguous tournament symmetry geometry, no asserted equivalence to a separate open conjecture.
