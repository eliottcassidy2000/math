# Rule 118: exact stationary seam from the single impulse

The [all-width moving-collar theorem](https://github.com/eliottcassidy2000/math/blob/aa8ef4b191dc425631d6c6661d2ce3c5899f6ccd/research/fermat-rule118-all-width-four-cycle-and-left-wedge.md) proves a stabilized 7/12 wedge, but its uniform deadline does not reach the stationary center. For the *single public impulse*, a two-cell overlap of two forward solutions gives the complete spacetime formula. This is a comparison rule, not a claim about Rule 30.

Let (f(a,b,c)=(118\mathbin{\gg}(4a+2b+c))\bmod2), with inputs left, center, right. Let (u_t(x)) start at the impulse at zero. Write (W_j(t)=0) for (j<0), (W_0=1), (W_1(t)=t\bmod2). For (j\ge2) put (j=2+3k+i), (0\le i<3), and read the bit at ((t+k)\bmod4) of the word (0101,0011,1110) for (i=0,1,2), respectively. Define (B(r)=0) for (r<0), and (B(r)=1) for (r\ge0) unless (r\equiv2\pmod3). Then for every (t\ge2),
```
u_t(x) = W_(t+x)(t)  for x <= 0;
u_t(x) = B(t-x)      for x >= 0.
```
The two definitions at zero agree.

## Proof of gluing

The left profile is a forward solution because (W_j(t+1)=f(W_{j-2}(t),W_{j-1}(t),W_j(t))); check (0\le j\le6) directly, then use (W_{j+3}(t)=W_j(t+1)) for (j\ge2). The right profile is a forward solution because (B(r)=f(B(r),B(r-1),B(r-2))). For (r<0) use 000, at (r=0,1) use 100 and 110, and from (r=2) onward repeat 011,101,110. The rules at 000,100,110,011,101 give 0,1,1,0,1 respectively.

At the two physical sites 0 and 1, the two profiles agree at every time (t\ge2): in the three time classes represented by (t=2,3,4) the pairs are respectively 01,10,11. The table repeats because ((j,t)\mapsto(j+3,t+3)) leaves (W_j(t)) unchanged for (j\ge2), and (B(r+3)=B(r)) for (r\ge0). Thus across the seam the site at 0 can use the left-profile stencil and the site at 1 can use the right-profile stencil. At time 2 the real row on ([-2,2]) is 10011, with zeros outside, and agrees with the glued profile. Induction now applies at every site.

## Consequences

- The stationary column from time 0 is exactly ((110)^\infty): its least eventual period is 3 and its density is 2/3.
- Every fixed spatial site is eventually 3-periodic. On the left, advance (j=t+x) and (t) together by three once (j\ge2); on the right wait until (t-x\ge0).
- If (N(t)) counts live cells, then (N(t+12)=N(t)+15) for (t\ge2). The left half through zero gains seven cells from one spatial period, the positive half gains eight. The count is (5t/4+O(1)), so the entire expanding cone has density 5/8, not the center density 2/3 or the left-wave density 7/12. For (t=2,\ldots,13) the counts are 3, 6, 5, 8, 9, 10, 10, 14, 13, 15, 16, 18.
- Agreement on two adjacent seam sites is sufficient to glue two radius-one forward solutions across their shared edge. A bulk density or a coarse collar period is not that agreement test. This gives a finite exact comparison for the [Rule 30 center questions](https://rule30prize.org/), without transferring the result to Rule 30 or to the integer Gilbreath wall.

An independent direct simulation compared 4,198,397 cone cells for (2\le t\le2048), with no disagreements.
