# The no-reread fault budget of the sharp five-parity Gilbreath edge

[Cauchy's marked edge](https://github.com/eliottcassidy2000/math/blob/483bdbc8e21d151a5b317fe750e2117a0c7a7c19/research/cauchy-gilbreath-sharp-edge-two-parities-optimal-fault-budget.md) ending at 11,116,307 has five unknown parity drivers, with observed word s of weight two. Certify this particular word against the six bad words of weight at most one. Require distance D=2e+f+1 from every bad word, for e incorrect reports and f flagged erasures, but now require **distinct effective linear queries**. The exact budget for D=1,...,16 is
```
2, 3, 5, 6, 8, 9, 11, 12, 14, 15, 18, 19, 22, 24, 27, 31
```
No bank has D>16. In particular one lie still costs five reports without reusing a mask; five lies cost 18 instead of 17, six cost 22 instead of 20, and seven cost 27 instead of 23. Only older parities are involved; this is not a claim about establishing the binary horizon.

## Exact reduction, also for more free parity drivers

Let the unknown word have n=m+2 bits, with two known occupied positions in the actual word. Of the n+1 differences between the actual word and the bad words, three are the two support units and their XOR. The remaining m differences are s+e_i at the unoccupied positions. The three marked differences span dimension two, and the remaining m are independent modulo their span. Thus a physical linear query has a unique signature (v,w), v in {000,110,101,011}, w in the m-cube. All signatures occur; only the all-zero signature is excluded as useless. This argument covers affine queries too if complements are identified as the same effective linear read.

Let c_0 be the number of reads in type 000 and c_1,c_2,c_3 the counts of the other types. Then c_0<=2^m−1, c_i<=2^m, and each sum c_i+c_j across the three nonzero types must be at least D. Define W_m(c) as the sum of the c largest weights of vertices of the m-cube (W_m(0)=0). The other differences jointly require
```
W_m(c_0)+W_m(c_1)+W_m(c_2)+W_m(c_3) >= mD.
```
These inequalities are also sufficient. Take the heaviest available vertices in each type. Full weight layers give an equal degree at every coordinate. In the one partial layer, take a family whose sum of squared degrees is minimal. If two degrees differ by at least two, there must be a selected subset containing the higher coordinate but not the lower whose single-coordinate replacement is not selected (the map to subsets containing the lower is injective). That replacement strictly improves the degree-square sum, a contradiction. Thus each type has coordinate totals differing by at most one. Independently permute the m coordinates of each type, aligning its larger totals with the presently smaller cumulative totals. This preserves balance to within one, so every final coordinate has at least the floor of the total divided by m. When m=0 simply omit the weight condition.

It follows that minimizing the sum of these four counts is an exact finite formula for every n. At m=3 use W=(0,3,5,7,9,10,11,12,12). In order of D, one set of minimizing counts is:
```
0,0,1,1 ; 0,1,1,1 ; 0,1,2,2 ; 0,2,2,2 ; 0,2,3,3 ; 0,3,3,3 ; 0,3,4,4 ; 0,4,4,4 ; 0,4,5,5 ; 0,5,5,5 ; 0,4,7,7 ; 1,6,6,6 ; 1,7,7,7 ; 3,7,7,7 ; 4,7,8,8 ; 7,8,8,8
```
The table is replayed by looping c_0=0,...,7 and 0<=c_1<=c_2<=c_3<=8, testing c_1+c_2>=D and the displayed weight inequality. Distinct signatures correspond to distinct XORs of older raw gap parities because the supplied submask transform is triangular and invertible. At D=16 the 31 possible nonzero masks are all necessary; for D>16 even the full bank cannot separate any fixed nonzero difference in more than 16 positions.
