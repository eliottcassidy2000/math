# An exact apex height envelope with the penultimate gap unread

Freeze the consecutive-prime ancestry through 80,420,113 as in the [unread-penultimate parity result](https://github.com/eliottcassidy2000/math/blob/e15b9fd58dea445f6dcc6b21a9804e3d5da74011/research/cauchy-gilbreath-full-apex-unbounded-unread-penultimate-parity.md). At depth 4,692,520 let F(u,v) be the apex after appending positive synthetic half-gaps u,v. The exact maximum over all positive u is

```text
max_u F(u,v) = max(v − 1,172,685, (v − 1,172,685) mod 2),
```

where mod 2 takes value 0 or 1. This extends the sharp parity-only interval to an exact height bound for *every* final input, without knowing or bounding the penultimate input.

## Two folds and one charge

Let B_i be the frozen old right diagonal, and let c_0=u, c_(i+1)=|c_i−B_i| be the penultimate diagonal. The final input is folded successively against the c_i. Pair forward folds at (2j,2j+1); if a=c_(2j), x is the incoming value and e=B_(2j), their composition is

```text
||x−a|−|a−e|| ≤ |x−e| ,
```

by the reverse triangle inequality, with equality whenever a≥max(x,e). The output parity is x−e mod 2, independently of a. This is a comparison between two folds, not a claim that single folds are monotone.

Write E_j=B_(2j), W=Σ_j E_j, and Y for the least integer ≥max(v,W) with parity v. After j pairs, maintain the upper bound b_j=Y−Σ_(i<j) E_i and parity b_j. For any permitted input 0≤x≤b_j, of that parity, the maximum of |x−E_j| is at x=b_j or x=b_j mod 2. If b_j≥2E_j, the former dominates. In the binary tail E_j is 0 or 1; the only extra case is b_j=E_j=1, whose parity forces x=1. Thus b_(j+1)=b_j−E_j remains a valid upper bound whenever the even-charge suffix starting at j is at least 2E_j for each nonbinary charge.

For this ancestry the verified old diagonal has B_i≤6, B_i≤1 from index 174 onward, and W=1,172,685, as read from the [even-apex stationary radius R=W+1](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md). At any nonbinary charge the remaining even-charge sum is at least W−174·6>12, so the condition holds. After the last pair the upper bound is Y−W, exactly the displayed formula.

For v≤W+1 that upper bound is 0 or 1, hence forced by parity for every u. For v>W+1 take u≥Σ_i B_i+v. Then every c_i≥v; all pair comparisons are equalities and all charges subtract without crossing zero because v>W. This attains v−W. In particular the example attaining the upper bound is explicit for every v.

The proof uses the actual old diagonal but makes no primality claim for the two replacement gaps and no uniform claim over other prime ancestries. The general suffix test applies to any even number of folds on a nonnegative integer ancestry.

## One row earlier: no finite upper envelope

The preceding odd depth has one unpaired final fold. Hold v fixed and take u≥Σ_i B_i+max(v,6)+1. Each forward pair then equals x↦|x−E_j|, and these exact paired outputs never exceed max(v,6). The unpaired center equals u minus its fixed old-diagonal prefix sum. It is larger than the paired output; the last fold therefore returns u minus a constant depending only on the frozen ancestry and v. Every sufficiently large integer output occurs as u varies. Thus removing just the last fold changes the exact finite unread-input height envelope into an unbounded one, despite the near-agreement of band counts on the bounded side of the two-gap transition.
