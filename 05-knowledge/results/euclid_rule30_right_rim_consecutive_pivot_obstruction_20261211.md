# Consecutive right-rim period pivots force a skipped site

11 December 2026. This is a parity calculation for the physical Rule 30 right-rim recurrence X' = X XOR ((X<<1) OR (X<<2)), separate from the ongoing long scan. Let s_i(t) be bit i, write all sums in F_2, and let v_m be the first changed bit between time 0 and P=2^m. The seed may be any nonzero finite word.

**Parity criterion.** For m>=1 and k=v_m,
    v_(m+1)=k+1  iff  sum_(t<P) s_(k-1)(t) = 1.
In particular, for m>=2, if v_(m-1)=k−1 then v_(m+1)>=k+2. So three consecutive dyadic pivots cannot occupy three consecutive bit positions in this range. For the single seed, the independently certified v_42=103 and v_43=104 already imply **v_44>=106** without reaching time 2^44. This lower bound alone does not extend the strong-connectivity certification.

## Proof of the parity criterion

Write Δ_R f(t)=f(t+R)+f(t). Triangularity implies Δ_P s_i(t)=0 for i<k and Δ_P s_k(t)=1 for all t. For a(t)=Δ_P s_(k+1)(t), the output XOR cancels and the OR has just one input flipped:
    a(t+1)+a(t)=1+s_(k-1)(t).
Hence Δ_(2P) s_(k+1)(0)=a(P)+a(0)=sum_(t<P) s_(k-1)(t), since P is even. The same shift by 2P is zero on all earlier sites. If the previous pivot is k−1, that column is complemented by a shift P/2, so its P-word is balanced; P/2 is even for m>=2.

## The next site can be tested using a quarter-horizon replay

Assume the previous pivot is k−1 and m>=3. Put Q=P/2, l=s_(k-1), z=s_(k-2), y=s_k, x=s_(k+1), b=Δ_Q y, and c=sum_(t<Q) l(t). Then the next candidate bit obeys
    Δ_(2P) s_(k+2)(0)
      = (1+c) sum_(t<Q) y(t+Q)
         + sum_(0<=e<Q, e even) (1+z(e)) a(e+1).

All these sums can be obtained from a replay of just Q ticks, given the already-computed initial states at Q and P: y(t+Q)=y(t)+b(t), b(t+1)+b(t)=1+z(t), and a follows the earlier recurrence.

For the reduction, at the original horizon the OR input pair (x,y) sees differences (a,1), so its difference is 1+x+a y. The parity of 1 vanishes over P. On shifting by Q, use y(t+Q)=y(t)+b(t), l(t+Q)=1+l(t), and a(t+Q)=a(t)+c+t (parities). The last identity follows from the derivative of a: the increment of a(t+Q)+a(t) is 1, and its initial value is c. Likewise Δ_Q x has derivative 1+y+b l, so its sum over Q even sites weighted cumulatively is sum_(e even)(1+y(e)+b(e)l(e)). Substitute into sum_(t<P)(x(t)+a(t)y(t)). Pair each even e with e+1 in sum a b, using l(e)=1+a(e+1)+a(e) and b(e+1)+b(e)=1+z(e). This gives the formula, with the constant Q/2 even for m>=3.

Direct literal recurrence checks gave 1,024 parity comparisons and 256 quarter-replay comparisons for the integer seeds 1 through 128 and dyadic depths through eight. The expression targets one bit, not the entire 2-adic clock. For the m=43 application the computation of that expression is not claimed here, and the current m44 scan remains an independent line of evidence.

## The exact next one-gap when only two-gaps intervene

Write g_L=v_L−v_(L−1). If g_L=1, then until the next gap of size at least three, its next possible one-gap is at the **exact echo index L+2^(L−1)**: all intervening gaps must be two, and if they all are two, the gap at the echo index is necessarily one.

Proof. Suppose there are r successive two-gaps after g_L=1, with 0<=r<=2^(L−1)−1. To test g_(L+r+1)=1, the parity criterion asks for the sum of s_(v_(L+r)−1) on a window of length 2^(L+r). Every two-gap lets us descend from the site one beyond the previous pivot to the site one before it and halve the time window. In detail: on a horizon 2Q, let the previous pivot be j with horizon Q. The column at j+1 has difference a=Δ_Q s_(j+1) with derivative 1+s_(j−1). For a time weight w of period dividing Q, summing the original column over 2Q gives sum_(t<Q) w(t)a(t). If sum_(t<Q)w(t)=0, discrete summation gives sum_(t<Q) w_next(t)(1+s_(j−1)(t)), where w_next(t)=sum_(0<=u<=t)w(u). When w_next also sums to zero, the constant disappears.

Starting with w=1, after d descents the weight is binomial(t+d,d) mod 2, by the hockey-stick identity. Lucas's theorem makes this weight periodic with a power-of-two period at most the least power of two >=d+1. Throughout the r descents, each half-window is at least 2^L and both involved weight periods divide 2^(L−1). Thus their sums vanish as used above. At the end the weighted column is s_(v_L−1)=s_(v_(L−1)), complemented by shift 2^(L−1). The remaining parity is therefore just the sum of binomial(t+r,r) on the first half 0<=t<2^(L−1). It equals one if and only if r=2^(L−1)−1: over this half the Lucas support has size 2^(L−1−popcount(r)). This proves both exclusion and the forced echo. The formula includes L=1 without requiring any descents.

**Consequence.** Let L_0=1, L_(a+1)=L_a+2^(L_a−1), starting 1,2,4,12,2060,..., and let A(m) be the number of terms at most m. Then for m>=1
    v_m >= v_0 + 2m − A(m).
Each gap of size >=3 pays for one unit of deficit from replacing a gap of size two by a one-gap. Between any consecutive one-gaps either there is such a paying gap (disjoint intervals, so count it only once), or their indices are linked by the echo recursion. Across the unpaid links the starting indices are increasing and each next start is at least the preceding end. Hence there are at most A(m)−1 such links, and the total unpaid deficit is at most A(m). This gives a near-2m lower growth bound with only iterated-logarithmic loss. No upper bound or next-pivot value follows.

Literal tests on integer seeds 1 through 256 through dyadic depth ten agreed, including 727 intervening two-gap checks and 256 forced-echo checks. This echo concerns the first changed site only, not the entire row phase.
