# Exact exterior-mass optimization on arbitrary binary boundary skeletons

This extends the [named two-shore nonstar gap](https://github.com/eliottcassidy2000/math/commit/336ac9c966ceaa3e770d0eb662fc697df7d1ce5c) and [extreme-ray classification](https://github.com/eliottcassidy2000/math/commit/d76c56ea1625a4ce50407dd9427c8668d8180b77). Let T be a binary word tree, one coordinate per edge, with nonnegative all order <=r marginal cells, r>=3. Fix a connected interior R. Contract each exterior component to one leaf of the resulting tree; call these boundary leaves L. If Y is their total mass, the hidden negative interior mass is Y-M, where M is total. Contraction preserves the order-r inequalities on retained edges. Conversely any contracted signed record lifts by putting its exterior masses on the attaching vertices and zero elsewhere in each exterior component; cuts of additional edges only remove zero subtrees. Hence this is an exact reduction, not a relaxation.

## 1. Closed real recurrence for every boundary skeleton

For each oriented branch, define f(v,parent) by

    f(v,p)=1 if v is an exterior leaf;
    f(v,p)=max(0, max_{u != p} f(u,v),
                     sum_{u != p} f(u,v)/(r-1)) otherwise.

The last term is harmless if fewer than r children, since then it is <=max child; in the splitter case choose all profitable branches (possible to include zero-profit branches). This is the maximum exterior mass attainable per unit of incoming subtree mass using extreme-ray local choices. The first choice stops, second passes, third splits equally into >=r branches. Therefore the exact real exterior ratio is

    max Y/M = max(1, max_{v with deg(v)>=r+1} sum_{u neighbor v} f(u,v)/r),

when L nonempty. The point atom at an exterior leaf attains 1. Every nonpoint extreme ray is rooted at a vertex with >=r+1 active branches and normalized outgoing totals 1/r; choosing all branches weakly increases the objective. Conversely the recursively maximizing choices build an extreme ray or a point atom. A two-pass reroot computes all messages in O(N) using totals and the largest two child messages. In particular this computes the sharp deficit for arbitrary interior shape, not just the number of cuts or a chosen named seam.

## 2. Exact integer budget for fixed total M

For a candidate median root, every outward subtree total lies in [0,H], H=floor(M/2). For nonroot vertex with incoming mass x, the local cap is sum of largest r-1 child totals <=x; at root cap r and budget M. At this median all other top-r tests follow automatically. Let F_v(x) be the maximum sum of boundary-leaf masses below v, conditional on incoming x. For an exterior leaf F_v(x)=x, for an unmarked leaf zero. At an interior vertex, maximize sum F_child(y) over integer 0<=y<=min(x,H) and top-k(y)<=x, with k=r-1. At root use x=M and k=r. If the root itself is an exterior leaf, add M-y to its only child's score (y is the child's total). Root at each vertex and take the maximum: every feasible record has a median, and any solution of these local tests yields a feasible record.

This exact DP is pseudopolynomial even for unbounded vertex degree. Use

    top_k(y)=min_{lambda integer >=0} (k lambda + sum_j (y_j-lambda)_+).

For fewer than k children this formula uses zero padding. For each x and lambda in [0,H] with k lambda<=x, a multiple-choice knapsack with capacity x-k lambda chooses child y, charge (y-lambda)_+, value F_child(y). O(N M^4) operations per candidate root, or O(N^2 M^4) overall; this is a conservative bound without message reuse. Store maximizing choices to recover the integer vector. No enumeration of marginal tables is needed.

## 3. Exact nonstar example: twelve exterior leaves

Take r=3 and a center with four satellite hubs, each having three private exterior leaves. There are 17 total skeleton vertices; interior is the five hubs. The real maximum Y/M is exactly 2 by the message recurrence (each satellite has downward factor 3/2, the center's root value 4(3/2)/3=2).

The full integer answer is

    M=6k+j, 0<=j<6:
    Y_max=12k + (0,1,3,4,6,8)[j],

except M=2 gives Y=2. The maximum hidden negative interior mass is Y_max-M. So full real efficiency occurs precisely at positive multiples of six. Residue losses from 2M are 0,1,1,2,2,2 (special M=2 loss2). At M=3 the real bound would allow six exterior units but only four are possible integrally.

Proof when the median is the center: a satellite of incoming integer x has leaf-sum maximum floor(3x/2), using two-largest cap x, achieved by balanced small entries and placing odd spare on one child. Sort the four incoming satellite totals x1>=x2>=x3>=x4. Maximize by x4=x3=c, x1+x2+c<=M, c<=floor(M/3), x1<=floor(M/2). For M>=3, take c=floor(M/3), use x1+x2=M-c and choose parity minimizing odd entries, subject to x1>=x2>=c. In residues j=0,1,2,3,4,5 valid increments above 2k for (x1,x2,c,c) are respectively (0,0,0,0),(1,0,0,0),(2,0,0,0),(1,1,1,1),(2,1,1,1),(2,2,1,1). For j2 this needs k>=1. If c is lowered by >=1, total leaf bound floor(3(M+c)/2) is at most the displayed optimum. At maximal c, the parity loss from sum floor(3x_i/2) is exactly half the number of odd x_i; the stated choices give the minimum possible (j3 forces four odds, j4 at least three, j5 at least two). These computations give the formula at every feasible positive M except M1,2, which follow directly by point atoms/half cap.

To exclude other medians for all large M, consider a satellite root. Let x be the total toward the center, and y1>=y2>=y3 the three private exterior leaf masses. The center-side score is <=9x/4 by successive top-two bounds. If x<=y3 then x<=M/3 and Y<=M+9x/4<=7M/4. Otherwise x+y1+y2<=M and y3< x, so sum y<=3(M-x)/2; hence Y<=3M/2+3x/4<=15M/8. A median at an exterior leaf has branch incoming x<=M/2. Its rank-two recursive message to the adjacent satellite is at most 9/4: the center child has message9/4, the other two exterior leaves each1, and (9/4+2)/2<=9/4. Thus Y<=M-x+9x/4<=13M/8. Both bounds are <=2M-2 for M>=16. For M<=15 direct exact DP over the three symmetry types of median proves the formula. The complete replay through M18 has 252,048 child allocation checks, no discrepancy. For reproducibility the optima by M1..18 are:
    1,2,4,6,8,12,13,15,16,18,20,24,25,27,28,30,32,36.

## Three archive translations

* [Pair-of-pants Golay torsion gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pants-boundary-gluing/archive-notes.md): preserve boundary component totals as an exact composable interface, not only count the boundary legs.
* [Witt-like local winding family](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md): the continuous message and integral replay are different layers, with an actual six-step residue loss rather than an inferred cellular-automaton period.
* [AS-C10 coupled denominator rays](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md): marked branching divisibility causes the real optimum to need denominator six; the integer cap computes exact loss on other rungs, without any transcendence transfer.

This is an exact finite boundary certificate. No representation of actual prime-gap dynamics or unconditional #151 density inequality follows.