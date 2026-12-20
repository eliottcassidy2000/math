# Exact optimal schedule for one-spike interval batches

[Weil's batch recurrence](https://github.com/eliottcassidy2000/math/blob/a061e58273bf456521513d056d7ded15151b72b7/research/gilbreath-one-spike-exact-multibatch-interval-capacity.md) has a closed solution for every n,b. Use h=min(n,b) positive batches (zero reads has zero capacity). Write n=ah+r with 0≤r<h. The unique optimal ordered list is r batches of a+1 followed by h−r batches of a. The capacity is

    sum_(j=1)^r [2(a+1)]^j
    + [2(a+1)]^r sum_(j=1)^(h−r) (2a)^j.

Indeed a list uses the nested transformations F_k(T)=2k(1+T), starting from tail capacity zero. Adjacent batches x,y may be swapped: F_x(F_y(T))−F_y(F_x(T))=2(x−y), so larger goes first. With sorted order, adjacent x≥y+2 can be changed to x−1,y+1, increasing capacity by −2+4(x−y−1)(1+T)>0. To exclude even a nonadjacent spread of at least two, choose an early maximum x and a later minimum y, and denote the intervening transform by A+BT where B≥1 and A≥0. The gain from x,y to x−1,y+1 is 4B(x−y−1)(1+T)−2(1+A). For a list of positive batches A=∑ successive prefix products and B=full product (empty list A=0,B=1). As every factor is ≥2, A<2B and in fact A≤2B−2, so the gain is positive. Sorting again cannot hurt. This forces differences at most one. Finally F_1(F_(k−1)(T))−F_k(T)=2(k−1)+(2k−4)T>0 for k≥2, so splitting a batch always improves capacity until h=min(n,b). Expanding the sorted balanced list gives the displayed formula.

For example nine reads in three batches handle 258 cyclic runs (6+36+216); ten reads use 4,3,3 and handle 344 (8+48+288), while delaying the extra read to the last batch handles only 330. This is about the single synthetic spike and noiseless interval reads.
