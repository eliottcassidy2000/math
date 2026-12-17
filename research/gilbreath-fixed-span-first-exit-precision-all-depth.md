# Sharp all-depth precision for the fixed-span synthetic first-exit wall

The [depth-eight census](gilbreath-depth-eight-fixed-span-sharp-precision-cutoff.md) has a closed-form explanation in the unrestricted positive half-gap model. With a synthetic leading 1, lock the first n−1 wall heights to 1, and compare final height 1 versus 3 at full depth n. Require equal spans and congruent half-gap input words. For every n≥6 the last dyadic modulus that can admit a rival is **2^(n−4)**, and the first that rules out all rivals is **2^(n−3)**. The upper bound applies even with a prime wheel; the all-depth lower bound is formal, and generally does not pass the wheel.

## Upper bound: a backward Pascal cap, then the exact span

Write x_(r,i) for the entry at row r, column i of the half-gap triangle. The wall update while its height is 1 needs x_(r,0) in {0,1}; the last driver is 0 or 1 for the surviving wall and 2 for height 3. Reverse the local fold inequality:
    
    x_(r,i+1) ≤ x_(r,i)+x_(r+1,i).
    
At top index i≤n−3, all left ancestors x_(j,0), 0≤j≤i, still lie in {0,1}. Induction with Pascal yields x_(0,i)≤2^i. Hence any two positive half-gap tapes congruent modulo 2^(n−3) agree exactly at every site except possibly the last. Equal span forces equality there also. No enumeration, admissibility, or distribution assumption enters.

## Matching formal construction

Let m=n−3, P=2^(m−1), b=m−2. Use the common prefix g=(1,2,4,...,P). Compare its two tails

    (P+1, b)   versus   (1, P+b).

They have the same span and agree mod P. Every prefix of the geometric ramp has driver 1. In the two triangles after appending the penultimate entry, the right edges are

    (P+1, 1,   P/2−1, P/4−1, ..., 1, 0)
    (1,   P−1, P/2−1, P/4−1, ..., 1, 0).

Indeed the right edge of the common prefix is (P,P/2,...,1). The first appended folds give the displayed unequal first two entries and merge after subtraction from P/2. Both penultimate apexes are zero. After appending the last entries b and P+b, the first two folds produce respectively P−b and b. Both then pass through the same scalar tail f_m of successive folds against (P/2−1,P/4−1,...,1,0).

For m≥3 one has f_m(m−2)=0 and f_m(2^(m−1)−(m−2))=2. The base m=3 is folding against 1,0. For the first evaluation, index the successive constants by 2^k−1: starting from j=m−2, after the fold against 2^k−1 the running value is 2^k−k−1 for every descending k from m−2 through 1. The first step is 2^(m−2)−1−(m−2); the induction uses 2^k−k−1−(2^(k−1)−1)=2^(k−1)−k≥0 for k≥2, giving the required next value. For the second evaluation, the running value after the first fold is 2^(m−2)−(m−3); inductively after the fold against 2^k−1 it is 2^k−k+1 (including k=1), since the next subtraction is nonnegative. The trailing zero changes neither value. This proves the final drivers are 2 and 0, hence the actual wall heights are 3 and 1.

Unlike the separate [fixed-precision height-growing aliases](gilbreath-all-precision-quadratic-ramp-sign-tape-alias.md), the height rival here stays exactly 3 while the input modulus grows exponentially with depth. It is the *span* read, in tandem with the earlier exact boundary caps, that makes the upper bound decisive. The growing-precision construction here is formal; indeed a given prefix might fail a small prime wheel. For a concrete jointly wheel-admissible alias at the sharp exponent n=8, use the separate minimizing pair in the depth-eight census.
