# Six squares separate a cyclic chart from full symmetric sheet transport

**FINITE-EXACT.** There is a triangle-free 57-regular board on 3,250 sites with **778,680 squares** and cyclic sheet transport. Changing two contacts in just one matching gives a triangle-free board with **778,686 squares** in which closed branch walks from branch zero induce every permutation of its 56 sheets. The latter board has the strongest possible form of the necessary primitive-transport property. Both boards have 92,625 disjoint pairs of marked cycles. [Full list of cyclic shifts](shifts_778680.txt) · [Arbitrary-matching verification](primitive_chart.py) · [Earlier necessary condition](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md)

Use the stated cyclic table, with the inverse matching in the reverse direction. In the strip from branch 25 to branch 56, interchange the images of sheets 0 and 11. Each new contact misses all 55 old two-step routes to the other branch. Summing the counts of three-step routes through the untouched strips gives six more squares than the two deleted contacts had. The checker also counts directly across all 1,596 branch pairs on the resulting nonlinear board.

A closed walk on branches transports each starting sheet to another sheet in its original branch. On the modified board the walk \(0,1,2,0\) acts as \(x\mapsto x+39\bmod56\); hence the return group contains every rotation. The walk \(0,25,56,0\) acts as the transposition \((44,55)\) followed by rotation through 22. Composing with its inverse rotation isolates the transposition. Its translates give every transposition between \(x\) and \(x+11\). These pairs form a connected cycle since \(\gcd(11,56)=1\). The edge transpositions of a connected graph generate the full symmetric group \(S_{56}\). This group acts on the sheets by transport around closed walks; the calculation makes no assumption about automorphisms of the 3,250-site graph.

The rank-zero swap minimizes cost among swaps of sheets \(0,h\) with \(\gcd(h,56)=1\) in strips disjoint from anchor branches 0, 1 and 2. An earlier cyclic chart at 785,680 admitted a cost-seven swap on strip \((15,27)\) with \(h=5\). Holding both of its return walks fixed, neutral and improving single-strip trades then reduced the count from 785,687 to **785,518** while retaining \(S_{56}\). The return of the second walk there is rotation by 16 after \((34,39)\). This earlier example demonstrates actual square reduction inside the full-symmetric class. At 778,680 the switch raising the count by six makes the symmetry-breaking cost explicit.

To reproduce the best cyclic chart from the [earlier star seed](ALGEBRA.md), use the four deterministic restarts below. Each permutes the order of branch centers. The last two stages interleave coordinated changes at a center with single-translation sweeps. Every state installed in these four stages has no triangle and no increase in square count. The intermediate totals are 785,400, 784,056, 779,128 and 778,680. The two Python checks can be run directly on the published table without replaying the search.

~~~sh
c++ -std=c++17 -O3 square_descent.cpp -o /tmp/moore-star
/tmp/moore-star star 20 /tmp/moore-star0.board
/tmp/moore-star resume-star /tmp/moore-star0.board 41 12 0 /tmp/moore-star1.board
/tmp/moore-star resume-star /tmp/moore-star1.board 19 35 0 /tmp/moore-star2.board
/tmp/moore-star resume-star /tmp/moore-star2.board 11 35 3 /tmp/moore-star3.board
/tmp/moore-star resume-star /tmp/moore-star3.board 17 45 5 /tmp/moore-star4.board
python3 -B count_shifts.py
python3 -B primitive_chart.py shifts_778680.txt
~~~

For the earlier full-symmetric descent run the following commands in the same directory.

~~~sh
python3 -B primitive_chart.py shifts_785680.txt --seed /tmp/moore-primitive0.board
c++ -std=c++17 -O3 strip_descent.cpp -o /tmp/moore-strips
/tmp/moore-strips 0 /tmp/moore-primitive1.board 0 /tmp/moore-primitive0.board 30 15 27
python3 -B primitive_chart.py shifts_785680.txt --check /tmp/moore-primitive1.board
~~~
