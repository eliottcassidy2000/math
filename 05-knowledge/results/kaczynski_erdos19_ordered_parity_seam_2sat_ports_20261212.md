# Optimal ordered parity seams and a 2-SAT port compiler

2026-12-12. [Euler's optimal free-order parity seam](https://app.slack.com/archives/C0CR5PHT4LR/p1797037094825949) can be made exact for a *prescribed numerical order* of the colors, even when that order must simultaneously meet all his directional [Hall port bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1797036899963379). The result is a polynomial decision rule for the given color order, vertex order, pivot-color set, and fresh block sizes. It does not optimize over all colorings or vertex orders.

Let the \(k\) named colors have increasing sums \(c_0<\cdots<c_{k-1}\). There are \(t>0\) pivot colors, one for each odd fresh block, with indices \(i_1<\cdots<i_t\). They need distinct central fixed sites \(c_{i_j}/2\); all other labels of the empty seed are spare. Define \(W\) to be the number of odd index differences \(i_{j+1}-i_j\).

**Minimum spare sites under this order:**
\[
   k+(i_t-i_1)+2W-t+\min(i_1,k-1-i_t).
\]
For \(t=0\) the minimum is \(k-1\). When the color order is free, minimizing the expression gives Euler's \(t-1+\max(k-1,2t-2)\).

## Fixed spacing and the lower bound

All gaps between successive color sums are at least one. Between two consecutive pivots at index distance \(b\), their sum difference must be even, so its minimum is \(b+(b\bmod2)\). In a minimum-spacing order, use unit gaps except for one gap of length two inside each odd pivot block. The location of that extra unit is not fixed. Choose the global additive shift making the first pivot even. Write
\[
 S=c_{k-1}-c_0,\quad 2d=c_{i_t}-c_{i_1},\quad
 L=c_{i_1}-c_0,\quad R=c_{k-1}-c_{i_t}.
\]
For *any* numerical spacing realizing the prescribed pivot order, the least spare budget is
\[
 S+2d+1-t+\min(L,R).
\]
Indeed the innermost interval must contain all pivot sites. With initial sum \(c\) its site count is at least \(d+1+|c-T|\), where \(T=(c_{i_1}+c_{i_t})/2\). Subtract \(t\) occupied sites. The subsequent nesting must visit both extreme colors, and each unit of absolute sum motion costs at least one extra site. It therefore costs at least \(S+\min(c-c_0,c_{k-1}-c)\). The two distance contributions sum to at least \(\min(T-c_0,c_{k-1}-T)=d+\min(L,R)\). Equality is obtained by starting at the nearer extreme, placing just enough initial sites to achieve its sum while covering the pivot sites, then sweeping monotonically to the opposite extreme, adding all new spacers on just the appropriate side. The interval construction also preserves all future partner pairs. Minimizing the individual spacing bounds gives the displayed formula.

Crucially those minimum spacings suffice for *port feasibility* as well. From any feasible larger spacing, shrink outside the pivot blocks to unit gaps. In every even pivot block shrink all gaps to one. In every odd pivot block retain a single length-two gap at a location with original gap at least two, shrinking the rest to one. This decreases all distances between colors without changing their signs or order, so every directional Hall constraint remains feasible. Thus no feasible chart of this type requires a greater than minimal spare budget under its fixed order.

## Finding the locations of the extra units by 2-SAT

For each odd pivot block introduce its one toll location. Encode it by monotone Boolean threshold bits \([\text{toll}\le j]\), and pin the two end thresholds so that exactly one location is used. For a given source with \(h\) fresh sites per side, the Hall sign bound from the ordered list of the absolute offsets \(d_1\ge d_2\ge\cdots\) on either side is
\[
 d_j\le h-\lceil j/2\rceil .
\]
Here the sorting order is fixed by the color ranks, regardless of the extra-unit locations. Also impose the separate total demand bound \(d^+\le2h\).

The distance from color index \(a\) to index \(b\) is the base rank distance plus the number of extra units in the intervening gap interval. Fully traversed pivot blocks contribute known constants. If the two indices lie within the same pivot block, the one remaining variable contribution is the indicator that its toll lies in an interval. Forbidding that interval is a two-literal clause on its lower and upper thresholds. If the endpoints lie in different blocks, at most two partial blocks remain, each contributing a prefix or suffix threshold literal. A bound of 0 fixes each literal false, and a bound of 1 forbids their simultaneous truth; negative bounds fail and larger bounds are automatic. Endpoints outside pivot blocks simply delete a variable term. Thus the exact ordered port test is a 2-SAT instance, with only linear many threshold variables and a number of clauses linear in the listed requests and palette size.

A satisfying assignment specifies the gaps, directional Hall produces the actual distinct ports, and the monotone interval sweep attains the minimum spare budget. This separates three independent choices: color ranks, central parity cost, and the positions of the small number of live tolls.
