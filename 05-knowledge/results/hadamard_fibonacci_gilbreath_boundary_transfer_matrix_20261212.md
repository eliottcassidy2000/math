# The whole Fibonacci/Gilbreath fiber census is a product of 2×2 matrices

Extend [the Fibonacci/Lucas extremum](hadamard_fibonacci_gilbreath_lucas_fibers_20261212.md). Let h≥2 be a lag, n≥2h, and let y_i=x_i XOR x_(i+h) for 0≤i<n−h, where x is a legal Fibonacci tape (no adjacent ones). When h is dyadic this is literally the time-h binary Gilbreath read.

## An exact square-matrix transfer at arbitrary depth

Write x_(r+th)=u_r XOR c_(r,t), with 0≤r<h, c_(r,0)=0 and c obtained by cumulatively XORing the observed y along that residue class. For each r, start a 2×2 all-ones matrix M_r indexed by the possible (u_r,u_(r+1 mod h)). For every *physical adjacent pair* of tape positions starting at that residue r, look up its two phase offsets c,c'. Forbid exactly the cell (1 XOR c,1 XOR c') in M_r. Use the actual two time indices; at r=h−1 the second position is in the next block, not the same block.

Then the exact fiber size is

    # {legal x giving y} = tr(M_0 M_1 ... M_(h−1)).

Indeed, choosing the initial bits gives exactly one tape with the prescribed lag read. Their legality is precisely the product of the tested matrix entries; summing over all colors of the cycle gives the trace. Thus each residue seam only needs the set of the **joint** phase pairs visited there, at most four bits per seam, not the chronological list of visits. The endpoint-guard and the relative phase are different sorts of information: the 2×2 state can be multiplied once the matrices are formed, but separate phase marginals do not determine which forbidden cells were hit. This is a finite transfer analogue of the phase-resolved tournament and LRC clocks, and uses matrix multiplication, not an identification of all matrix identities with Hamilton counts.

## Two-block census and surjectivity

For n=2h and a mixed output word w, ignore the crossing of the two copies for a moment. The initial block u and the second block u XOR w must separately be legal. In a run of ones of w, u must alternate, with two phases. At each change of w, the unchanged bit of u adjacent to the run is forced to zero. Thus there are

    P=2^(number of one-runs) ∏_{zero-runs} F_(m+2)

choices before the cross seam, where m is the length of that zero-run after deleting the forced positions at its ends (if the run is a singleton, delete it at most once). Under this product measure the initial and final components are independent, since w is mixed. The crossing forbids exactly (u_last=1, u_first XOR w_first=1). Its correction factor is 1−ρ_Lρ_R. At a boundary inside a one-run the corresponding ρ is 1/2; if the boundary is in a zero-run, its ρ is F_m/F_(m+2), including zero when forced. For the all-zero word the exact count is L_h; for the all-one word there is one phase if h is even and two if h is odd. In particular **all 2^h outputs occur** at n=2h, even though at longer tapes some outputs are not possible.

The complete h=8,n=16 frequency table (fiber size → number of outputs) is

    1:1  2:3  3:13  4:27  5:2  6:46  8:51  9:3
    10:14  12:43  13:2  15:2  16:21  18:4  20:10
    21:2  24:1  26:8  34:2  47:1

For example a single 1 at the first address has 34 lifts; a single 1 at the second has 26. The valuation/weight profile idea that motivated the comparison never substitutes for a marked join. For longer tapes, the trace formula is the exact same seam recursion without having to walk through all the legal input words.
