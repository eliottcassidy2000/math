# Three equal short gaps: exact wheel test and a smaller primorial price

**PROVED in the full-wheel admissibility model.** Let t=2^n for odd n≥3 and M=(t−2)/3, so M is even. Use exactly three short gaps A and the rest long gaps B in a hot depth-t word. Both are positive even and A<B. Write B_min for the least admissible B among these words. Then
    B_min is divisible by P(M+1) = ∏_(p≤M+1) p,
    1 ≤ liminf log(B_min)/M ≤ limsup log(B_min)/M ≤ 7/5 .
Thus three shorts already beat the two-short logarithmic price at these depths: the upper coefficient relative to t is 7/15, versus 1/2 for two shorts. The exact lower primorial is attained at t=32 and t=128; its attainment at every large t here is not proved. This extends the [two-short-gap model](https://github.com/eliottcassidy2000/math/blob/354b20293876ab61a24ec242afa06ee7b12cf04a/research/fermat-gilbreath-two-short-gaps-half-primorial-at-dyadic-depth.md), not a leading-wall or consecutive-prime result.

The endpoint-only Pascal row forces exactly one short endpoint. Reversal puts it first. The three short gaps then separate at most three long runs containing a total of t−2=3M long gaps; one run has at least M, forcing every prime ≤M+1 to divide B. For the upper bound use the equal-run word (A B^M)^3.

## Exact wheel test for the equal-run layout

At p dividing B, only 0,A,2A,3A occur. Take A≡0 mod 6 and use B even, so p=2,3 pass as well. For an odd prime p>M+1 not dividing B, normalize by B, put c=A/B mod p and d=c+M mod p. The offsets consist of 0 and three arcs of length M+1 with starts c,c+d,c+2d. If e=min(d,p−d), their cyclic starting gaps are e,e,p−2e, including the coincidence case. Arcs of equal length leave exactly max(g−M−1,0) uncovered residues in a starting gap of size g. Hence the arcs alone fill the wheel iff
    ceil((p−M−1)/2) ≤ e ≤ M+1.

The extra offset 0 cannot turn a failure into success at these odd primes. To fill all with only that one extra offset, the large gap p−2e must equal M+2 (if e=M+2 there are already two holes). For d=e the unique hole is c+2e+M+1=3e+1 mod p. It equals zero only if p=3e+1, which together with p=2e+M+2 gives p=3M+4, even. For d=−e the hole is c+M+1=1−e mod p, so zero would require e=1 and p=M+4, also even. The degenerate e=0 case cannot fill with one extra offset since p≥M+3. Counting both signs gives the exact number f_p of bad A/B classes:
    M+2                 if M+1<p≤2M+3,
    max(0, 3M+5−p)      if p≥2M+5.
Thus the test is a one-dimensional interval even with three equal runs, but the tail wheel has a different cutoff than the [two-arc single-short case](https://github.com/eliottcassidy2000/math/blob/f48453c9b556fcd965d4141b2e8e33475f1ba2b7/research/erdos-gilbreath-one-short-gap-minimal-full-wheel-scale.md).

## Upper bound by a partial CRT and a counted tail

Fix any b>7/5 with b<2 and choose B=P(bM) (real cutoffs mean every prime at most that value). At all odd primes bM<p≤(13/5)M impose c=−M, which aligns all three arc starts and leaves the wheel incomplete. Together with A≡0 mod 6 this gives one CRT progression of modulus 6Q. The prime number theorem gives log B=(b+o(1))M and log Q=(13/5−b+o(1))M. Thus it has exp((2b−13/5+o(1))M) entries with 0<A<B. The remaining primes run from (13/5)M to 3M+4, number m=(2/5+o(1))M/log M. Their bad proportions are at most 2/13+o(1), by the exact wheel test.

Use the [same Bonferroni CRT count](https://github.com/eliottcassidy2000/math/blob/849ccf28a3fb3e4d66a8da44fcc72c1b81bb52ab/research/cauchy-gilbreath-primorial-exact-all-sufficiently-large-dyadic-blocks.md) through the largest odd order at most m/2. Counting each bad intersection in its residue classes incurs a summed rounding error at most 2^m(3M+4)^(m/2)=exp((1/5+o(1))M). The independent-event tail error is exponentially smaller than the surviving product because 2√(2/13)<11/13. The surviving main term has exponential rate 2b−13/5>1/5, so a witness exists. Let b decrease to 7/5. Unlike the two-short case this argument does not keep B at P(M+1); enforcing every early alignment there would be too costly.

## Small exact instances

At t=8 the lower primorial is 6. In any admissible word A must be a multiple of 6 (the 3-wheel sees 0,A,2A,3A because 3 divides B), so the minimum is 12, attained by equal runs (2,2,2) and A=6. At t=32 the lower primorial 2310 is attained with long-run lengths (8,11,11) and A=18. At t=128 the lower primorial 13082761331670030 is attained with all three long runs 42 and A=67891440. Each is checked by reducing its offsets modulo primes ≤t+2; no prime above that threshold can exclude it.
