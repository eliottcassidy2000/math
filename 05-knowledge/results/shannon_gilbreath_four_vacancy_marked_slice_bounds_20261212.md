# Small-side marks propagate through four, five and six vacancy factors

Following [Lagrange's exact two-factor result](https://github.com/eliottcassidy2000/math/commit/6ec781f99423d80151f66207aa4defea714c4458) and [Euclid's three-factor lower bound](https://github.com/eliottcassidy2000/math/commit/499fc8dfda21618a6903ebecbee09b9853afd08a), write \(R_t\) for the Boolean rectangle cover number of \((J_6-I_6)^{\otimes t}\). Then
\[
R_4\ge185,\qquad R_5\ge621,\qquad R_6\ge2079.
\]
Just iterating the ordinary one-coordinate count from \(R_3\ge55\) gives 184, 614 and 2047. The stronger counts retain the deficits of the actual cuts, rather than just counting slices. These are cover numbers, not prime-run results.

## The seed: at 55 every label has a mark, and the mean area deficit is at least four

Enlarge each rectangle to a product of directed cuts \(A_i\times A_i^c\). For a factor \(i\) let \(\Delta_i=\sum_b(9-|A_{bi}|(6-|A_{bi}|))\) over the rectangles \(b\). An unbalanced cut has a small side of size one or two; its members are called marked by that cut. Such cuts cost four or one units of deficit, respectively.

In a three-factor cover of size 55, slicing in one coordinate shows \(55\cdot9-\Delta_i\ge30\cdot16\), so \(\Delta_i\le15\). Choose labels \(z,w\) in two different coordinates, B and C, and partition the 55 rectangles into four groups by the sides containing \(z,w\). Within a group, each directed pair on A must see a cover of a \(5\times5\) grid of partners for \(z,w\). Call a group small if it has at most 13 rectangles. There is a small group in every such partition.

Here is the marking rule. If all its B partner sides have size at most three and all its C partner sides have size at most four, even three rectangles cannot cover the grid: each of the five B partners needs at least two appearances (one C side never reaches all five), while three B sides supply at most nine. Thus each A pair would need at least four rectangles from the group, requiring at least \(120\) first-axis incidences, whereas 13 rectangles supply at most \(117\). This also holds with B and C exchanged.

If \(z\) is unmarked, pick \(w\) not marked by any singleton cut (there are at most three on each axis). The marking rule then forbids all four groups from being small, a contradiction. So **every label on each axis is marked**, giving \(\Delta_i\ge3\).

If \(\Delta_B=3\), exactly three medium cuts mark a perfect matching, so each \(z\) is marked in a unique B row and on a unique side. If \(\Delta_C\le4\), C cannot have a singleton (one singleton and no other defect would fail to mark all labels). Its medium cuts have at most eight small-side appearances across six labels; at least four labels have a unique mark. For a fixed \(z\), consider the B group whose side is opposite its unique mark. For every \(w\), both of its C sign groups have size at least 14, by the marking rule. So this B group has size at least 28. The B group on the side of the mark has at most 27 rows. For every \(w\) its two C sign groups include one small group, and this group must contain a row marking \(w\) on C by the marking rule with axes exchanged.

It follows that all C rows carrying a unique label mark must lie in that same B group, for every \(z\). There are at least two such rows. Their cuts on B must be identical, whose source comprises precisely those \(z\) whose unique mark on B has source sign. This set is a union of matching pairs, and is neither empty nor full, since these rows have nonempty cuts. Consequently both rows are medium on B. But the three medium rows on B have disjoint small sides, so two cannot have identical cuts. Thus \(\Delta_B=3\) forces both other deficits to be at least five. In particular every 55-cover has total deficit at least 12. This also gives the marked profile: every axis meets all six labels, and a perfect-matching defect on one axis cannot coexist with a defect of four or less on another.

## Transport

For a \(t\)-factor cover write \(n\) for its size and \(d=t^{-1}\sum_i\Delta_i\). Suppose every \((t-1)\)-factor cover satisfies \(n+\beta d\ge B\) with \(\beta\ge0\). Fix a coordinate \(i\), slice on its 30 directed pairs, and sum the inequality. A rectangle \(b\) occurs \(|A_{bi}|(6-|A_{bi}|)=9-\delta_{bi}\) times. Its contribution to the deficits on the other axes is multiplied by this number, which is at most nine. Summing also over \(i\) and dividing by \(9t\) gives
\[
n+(\beta-1/9)d\ \ge\ (10/3)B.
\]
The separate size bound \(d\le9n-30R_{t-1}\) holds by summing the unweighted slice bounds. These facts apply to arbitrary covers, with no balanced-only assumption.

* For \(t=3\), Euclid excludes \(n<55\). At \(n=55\) the mark argument gives \(d\ge4\). Hence \(n+d/4\ge56\) for all covers.
* For \(t=4\), transport gives \(36n+5d\ge6720\); use \(d\le9n-1650\) to get \(n\ge185\). At sizes 185 and 186 it gives \(d\ge12\) and \(d\ge5\), respectively (the latter by integrality of \(4d\)). Therefore \(n+d/5\ge187\).
* For \(t=5\), transport gives \(45n+4d\ge28050\); use \(d\le9n-5550\) to get \(n\ge621\). At sizes 621, 622 and 623 the least possible \(5d\) from that inequality is 132, 75 and 19, respectively. Thus \(n+d/9\ge623+19/45\) for all covers.
* At \(t=6\), transport cancels the deficit coefficient and gives \(n\ge\lceil(10/3)(623+19/45)\rceil=2079\).

The only finite local counting input beyond the cited rank bounds is the five-partner obstruction. For example, this literal replay tests every ordered triple of allowed partners on its restricted side and reproduces the integer profile:

~~~js
const count = m => m ? 1+count(m&(m-1)) : 0;
const small = Array.from({length:31},(_,i)=>i+1).filter(m=>count(m)<=3);
let checks=0;
for (const a of small) for (const b of small) for (const c of small) {
  if ([0,1,2,3,4].every(j => (a>>j&1)+(b>>j&1)+(c>>j&1)>=2))
    throw Error("three sides reached all five twice");
  checks++;
}
const least = (t,n,U,V) => Math.ceil(t*Math.max(0,U-V*n)/(t===4?5:4));
console.log(checks, [185,186].map(n=>least(4,n,6720,36)),
                    [621,622,623].map(n=>least(5,n,28050,45)));
// 15625 [48,20] [132,75,19]
~~~
