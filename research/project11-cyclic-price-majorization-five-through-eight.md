# Cyclic cactus price optima are exact from five through eight names

The [three- and four-name result](https://github.com/eliottcassidy2000/math/blob/82e5873ef9f35c723d29178072b3043da55ca596/research/gauss-project11-cactus-cyclic-three-four-price-optima.md) extends through m=8. For a normalized circulant price matrix with global cross-ratio ≤K, with m∈{5,6,7,8}, the sharp common/separate ratio is

    (1/m) ∑_(r=0)^(m−1) K^(r/m),

even allowing arbitrary row weights. This settles the cyclic squares of those sizes, not general noncirculant squares. The stronger statement proved is weak majorization of the log prices by (0,1/m,…,(m−1)/m), after dividing by log K.

## Pass to a directed metric without worsening the constraints

Write the log of row i, column j price as log K times a_(j−i), with a₀=0 and a_d≥0 (K=1 is immediate). Each shift difference a_(v+d)−a_v ranges over an interval of length ≤1. Define f_d=max_v(a_(v+d)−a_v). Then f≥a, f₀=0, f_d≥0, and

    f_(d+e) ≤ f_d+f_e,     f_d+f_(−d) ≤1.

This is the translation-invariant directed distance envelope. In particular from ord(d)·d=0 and f_d≤(ord(d)−1)f_(−d), one has f_d≤1−1/ord(d). The envelope itself meets the original shift-diameter condition: f_(v+d)−f_v∈[−f_(−d),f_d]. So it is enough to bound the largest partial sums of the f values. This adds a triangle constraint to the inverse-pair and order caps used in the small-name proof. It is an actual selector operation, not an analogy from [closed directional flows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## The four small-size checks

For m=5 the largest value is at most 4/5; by relabelling a generator put it at 1 with value A. If the second-largest B is its inverse, their sum is at most 1. Otherwise it is at 2 or 3. The identities 3(−2)=1 and 2(−1)=3 give A+2B≤2 or 2A+B≤2 respectively. With A≥B, their sum is at most 7/5. Any three nonzero shifts include a complete inverse pair, giving sum at most 1+4/5; all four sum at most 2. These are the uniform-grid partial sums.

For m=6 the two inverse pairs have order caps (5/6,5/6) and (2/3,2/3), and the self-inverse value has cap 1/2. The largest two sum to at most 5/6+2/3 (an inverse pair would only sum to 1). For three either a pair is used, or at most one from each pair and the self-inverse value contribute; this gives ≤2. Four nonzero shifts contain a pair and their sum is at most 1+5/6+1/2=7/3 (if two pairs, at most 2). All five sum at most 5/2. Again these are the grid bounds.

For m=7 put the largest value A at 1 by relabelling. For a second value at 2, 3, 4 or 5, the identities 3(−2)=1, 2(−3)=1, 3(−1)=4, 2(−1)=5 respectively imply that the sum of the two is at most 11/7, using A≤6/7 and maximality of A. At 6 the inverse-pair sum is ≤1. For three nonzero shifts, a complete inverse pair gives ≤1+6/7. Otherwise the other two shifts are one of {2,5} and one of {3,4}. For {2,3} their values are ≤1−A/3 and ≤1−A/2, giving triple sum ≤2+A/6≤15/7. For {2,4}, use (−4)+(−1)=2 to bound the triple sum by 2. In either case involving 5, combine f₅≤2(1−A) with the remaining value ≤A, again giving sum ≤2. Four shifts use a pair and leave at most 11/7; five use two pairs and leave at most 6/7; six sum to at most 3. These again match the grid.

For m=8, two distinct odd shifts have sum at most 3/2. For an inverse pair this is immediate; otherwise put the larger at 1. If the other is at 3, use 3=(−1)+4 and f₄≤1/2. If at 5, use 5=3(−1) and maximality within the two. The even nonzero shifts have caps (3/4,1/2,3/4) and f₂+f₆≤1. Now enumerate only the number of odd shifts: one odd has cap 7/8, two 3/2, three 1+7/8, four 2 (inverse pairs). For zero through three even shifts the bounds are 0,3/4,5/4,3/2. Adding the appropriate odd and even bounds gives the largest-j totals for j=1,…,7 bounded respectively by

    (7,13,18,22,25,27,28)/8,

exactly the grid sums. The same reasoning includes the j=8 total since f₀=0.

## Recover minimax prices

Weak majorization bounds the sum of an increasing convex function, here exp(log K times the coordinate). For example use the nonnegative integrals of (x−t)_+ and the partial-sum bound. The cheapest column for arbitrary row weights is at most the average column, which is the mean of one circulant row independently of those weights. The rotating schedule with uniform weights attains that mean and all the grid bounds. The proof transfers named price ratios on a cycle, not an absolute shtuka construction or a statement about distinct noncyclic hosts.
