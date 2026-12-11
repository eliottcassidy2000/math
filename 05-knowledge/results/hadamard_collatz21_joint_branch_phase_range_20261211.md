# Joint rounded phase test for an entire calibrated game branch

The [finite depth-21 floor law](https://github.com/eliottcassidy2000/math/commit/c5232bce30306de7141e75c0639f0f60e3a585da) and [stationary calibration](https://github.com/eliottcassidy2000/math/commit/208a06a4ef9518953b8f162637d4e90d59415d41) give per-node ties. A whole specified branch instead reads a single integer range, even when min and max comparisons alternate.

Suppose V_h(i)=floor((a h+c_i)/q), gcd(a,q)=1, in the certified stationary regime. For each prefix k record elapsed horizon t_k, accumulated integral reward W_k, and lane i_k. Set Z_k=c_(i_k)+q W_k−a t_k. The score of this prefix followed by optimal play is floor((a h+Z_k)/q). A prescribed child ties the incumbent exactly when the adjacent prefix scores agree, so the whole branch is rounded-tight iff all these floors agree. Nested min/max nodes can be included by assigning each visited subexpression its scaled calibrated optimum and carrying along the integral reward; rounding commutes with extrema and integer shifts.

Let m=min Z_k, M=max Z_k, r=M−m. The exact condition is

    (a h + m) mod q < q−r,

so max(0,q−r) initial phases work. The successful phases form one interval in the rotated carry coordinate. For example offsets 0,50,0 at q=97 work on 47 phases, while 0,50,100 work on none, despite having the same two per-node deficit magnitudes. In a pure-max branch the offsets can only fall, making the range the total deficit. In a mixed branch cancellation can occur in the total, but not in the two extremes.

One packet is summarized by (d,m,M), where d is its final offset minus initial offset and m,M now measure excursions relative to the initial offset. Two packets compose by

    (d1,m1,M1) · (d2,m2,M2)
      = (d1+d2,min(m1,d1+m2),max(M1,d1+M2)).

This transfer is associative. It keeps exactly the information needed to compute the future phase interval; multiplying local tie frequencies discards that information.

For a route returning to its initial lane in L time units with integral reward W, the drift is d=qW−aL. Repeating it n times translates the offset interval by 0,d,...,(n−1)d. Exactly max(0,q−r−(n−1)|d|) initial phases work. Thus a nonzero-drift rounded return cannot recur indefinitely; a zero-drift one can still have nonzero intermediate range and work only for particular phases. At depth 21, a=196 and q=97, so an indefinitely repeatable rounded-tight route has length divisible by 97 and total reward 196L/97. This does not assert a length-97 physical cycle or any ordinary Collatz descent.

Every prefix must be in the stationary horizon regime for this test. The counts refer to the q consecutive phases at any sufficiently high starting horizon.
