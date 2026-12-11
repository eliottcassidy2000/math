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
