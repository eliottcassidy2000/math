# Exact gaps between consecutive weighted Ferrers losses

[The greedy Ferrers decoder](https://github.com/eliottcassidy2000/math/blob/1b0e531e9c1223606bace037bc066210bfd7c91b/research/gilbreath-batch-ferrers-greedy-decoder-and-extrema.md) proves that batch-reorder losses of the fixed multiset are strictly ordered by the reversed row lengths. This gives the entire consecutive-gap distribution, without listing the binomially many schedules.

Write F_Z(b)=1+Z+...+Z^(b-1), and use X=2(a+1), Y=2a (in fact X,Y≥2 suffice). There are r high and ℓ low batches. For 1≤j≤r and 0≤b<ℓ, the gap
```
G(j,b) = 2 [ X^(j−1) Y^b − F_X(j−1) F_Y(b) ]
```
occurs with multiplicity binom(ℓ−b+r−j−1,r−j). Add multiplicities if two listed values agree.

Indeed any consecutive jump in reversed lex order changes its largest differing row j from b to b+1. The earlier j−1 shorter rows must all have been b, maximizing the preceding block, and must all become zero at the start of the next block. The later r−j rows are common and form an arbitrary nondecreasing list in [b+1,ℓ]. Counting those lists gives the multiplicity, and subtracting the old earlier subtotal from the increment in row j gives exactly G(j,b). Every listed jump is realized in this way.

For the batch parameters X=Y+2, the largest gap is at (r,ℓ−1), achieved exactly once. In fact for any X,Y≥2, the difference G(j+1,b)−G(j,b) is 2X^(j−1)[(X−1)Y^b−F_Y(b)]>0. Likewise G(j,b+1)−G(j,b)=2Y^b[(Y−1)X^(j−1)−F_X(j−1)]>0. Thus the smallest gap is the unique *type* (1,0), equal to 2; it appears binom(ℓ+r−2,r−1) times. As a share of all adjacent pairs that tends to ρ(1−ρ) when r/(r+ℓ)→ρ in (0,1). Hence a positive fraction of adjacent orders differ by only two despite exact injectivity of the unrounded scalar. This is a statement about synthetic interval scheduling, not prime differences.
