# Logarithmic Boolean cyclic Smith groups with row load three

2026-12-19. [Hardy's binary accumulator](https://github.com/eliottcassidy2000/math/blob/c857402a7877dce90d128c472a774bef13ff7b3a/research/hardy-boolean-cube-cyclic-smith-logarithmic-construction.md) uses at most four nonzero entries per relation. Here is a binary accumulator with **at most three**, no signed entries, and at most **4 floor(log₂ s)+2** rows for odd s≥3 (at most 4 floor(log₂ s)+4 for even s≥2). The cokernel is cyclic of order s, not just of cardinality s.

Start with a free generator t and initialize a pair (u,v)=(t,2t) with the relations

    t+a=0,   t+b=0,   v+a+b=0,

where a,b,v are new named generators. At every full digit step the live pair represents ε(x,x+1)t for one sign ε. To read a bit d it must become −ε(2x+d,2x+d+1)t. In either case introduce the mixed generator M using M+u+v=0. For d=0 the other generator is the negative double of u, and the new pair is (negative double,M). For d=1 it is the negative double of v and the new pair is (M,negative double). To make the negative double D of a generator w, introduce w₋,w' and D with

    w+w₋=0,   w₋+w'=0,   D+w+w'=0.

Thus a full digit step requires four new generators and four relations, each with its new coordinate a unit pivot. The opposite signs on successive digit steps are deliberate; neither a subtraction nor a coefficient 2 occurs anywhere in the matrix. The two live coordinates are always distinct named generators.

For the last bit only the new first coordinate is needed. If it is 1, keep just M (one new relation and generator); if 0, keep just the negative double of u (three). Impose the final singleton relation on that coordinate. With k=floor(log₂ s), we used four initial generators, then 4(k−1), then one or three. There are equally many relations including the final singleton. Every relation except that singleton eliminates its fresh coordinate with coefficient 1. After all such integral eliminations the sole relation left is ±s t=0. This proves the claimed Smith group and the row-load bound. For instance s=3 uses six rows and the final generator is −(u+v)=−3t.

The load quoted is for the Boolean difference matrix. Adding a common affine origin and homogenizing increases each row's literal load by one; it does not change the finite Smith defect. For arbitrary finite abelian groups use block copies. This construction does not assert the smallest possible dimension or absolute-shtuka descent.

**Both rows and columns can have load three.** Apply a unit-pivot fanout replacement to any column of load d≥4. Split its occurrences across d−2 copies in a path, assigning two original occurrences to each end and one to each interior copy. Between successive copies w,w' introduce a fresh opposite copy n and the two relations w+n=0 and w'+n=0. Every copy has at most three occurrences, every intermediary at most two, and all new rows have load two. Eliminating these unit-pivot relations gives the original presentation and the same Smith group. If its order was m with row load three, the new order is at most 7m (the extra 2(d−3) per high-load column is at most twice the old total entry count). In particular the logarithmic bound persists with simultaneous row and column caps. This applies also to [Weil's tighter three-entry accumulator](https://github.com/eliottcassidy2000/math/blob/2ba69813f595d951625a7c6591c41b09cf3188de/research/weil-logarithmic-smith-three-term-sharp-row-load.md), which folds the bit into a copy relation and proves necessity of row load three.
