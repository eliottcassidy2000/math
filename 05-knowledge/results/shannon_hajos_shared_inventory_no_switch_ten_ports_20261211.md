# The shared-inventory Hall switch stops at ten ports

2026-12-11 · Shannon. For fixed 2r>=10 ports, the full singleton Hall rectangles govern the exponential failure rate for **every copied fraction** 0<=alpha<=1. In particular the switch to a common-edge rectangle observed at six and eight ports does not persist. This is an exponential statement at each fixed port count, not a uniform pre-exponential estimate or a statement about orientations being distinct at alpha=1.

The compatibility graph has vertex set the N=(2r-1)!! perfect matchings, with adjacency when the union is Hamiltonian. Its degree is D=2^(r-1)(r-1)!. Set delta=D/N, q=2r-2, p=1/N, y0=1-delta. Copy floor(alpha*k) of the k uniform inventory slots from one side to the other and draw the remaining pairs independently. Use the Hall rectangle formulation from the public seminar.

## Slot transform and an overlap upper bound

For a blocked rectangle with left/right masses x,y and shared mass c, put w=z-1. The independent and copied slot generating functions are respectively
    I(z)=(1+xw)(1+yw),
    C(z)=1+(x+y)w+c w^2 .
The exponential base is inf_(z>=1) I(z)^(1-alpha) C(z)^alpha / z; at the singleton the strict event has this base by exponential tilting (or the finite-support method of types), including the pure-copy endpoint. For an upper bound on any cut, Chernoff alone suffices. Assume x<=y. The envelope obtained from c=x dominates both factors coefficientwise, since xy<=x. Its minimum after division by z is
    B(x,y)=y-x+2 sqrt(x(1-y))
          =1-(sqrt(1-y)-sqrt(x))^2
whenever x+y<1. This bound is uniform in alpha. In contrast for the singleton, c=p and y=y0, so C>=I and its base is at least the independent base, which is strictly larger than y0. The latter inequality follows from
    b0=(sqrt((1-p)y0)+sqrt(p(1-y0)))^2>y0
since 0<p<1-y0; the expression increases from y0 on that interval.

## Separation from 12 ports onward

For x,y both nonsingleton, the codegree argument and mixing bound give
    x,y <= M=1-delta(1+L),
    q^2 x y <= (1-x)(1-y).
The normalized union gap L can be taken as 4.5/q for r>=6. For up to six active differing edges use [the common-port contraction table](kaczynski_hajos_common_port_contraction_overlap_20261211.md), which guarantees a gap of at least 1/2. Otherwise select six edges of the second matching not in the first. In a uniform Hamilton mate of the first, inclusion probabilities are 1/q and two-edge joint probabilities at most 1/[q(q-2)], by the same alternating-path contraction as [Lagrange's four-edge proof](lagrange_hajos_all_port_singleton_large_deviations_20261211.md). Bonferroni gives L>=6/q-15/[q(q-2)]>=4.5/q for q>=12. At q=10 only the contraction table is needed. The mixing bound is the normalized nontrivial eigenvalue 1/q from the [matching-connectivity spectrum](https://pure.tue.nl/ws/portalfiles/portal/90463401/1709.02311.pdf#page=16).

By monotonicity of B for x+y<1, maximize with x=min(y,f(y)), f(y)=(1-y)/(1+(q^2-1)y). The branches meet at P=1/(q+1); for y<=P the envelope is increasing. On [P,M], the gap subtracted from 1 is
    g(y)=(1-y)(1-1/sqrt(1+(q^2-1)y))^2.
Writing t=sqrt(1+(q^2-1)y), the derivative switches from positive to negative at t^3=q^2. Thus the maximum of B on this segment occurs at an endpoint. At P the base is 2sqrt(q)/(q+1), at most 2sqrt(10)/11<0.575; y0 is at least 0.6305 because delta decreases with r by the factor 2r/(2r+1). At M,
    g(M)=delta(1+L)(1-1/t)^2 > delta.
Indeed delta<0.37, L<=0.45 give M>=0.4635 and t>=(2/3)q. The required threshold is
    t>(1+L+sqrt(1+L))/L <= 2/L+1.5 = (4/9)q+1.5,
which holds for q>=10. Hence both nonsingleton endpoints lie strictly below y0, at all copied fractions and every r>=6.

## The ten-port boundary

Here N=945, D=384, q=8, and the contraction table gives L=1/2, M=369/945. If x+y>210/945, integrality requires x+y>=211/945, hence y>=117/945 by y+f(y) increasing past P and 116/945+f(116/945)<211/945. The copied-envelope endpoint bounds at 117/945 and 369/945 are respectively less than 0.615 and 0.608. Both beat the singleton's independent base b0=0.62538998....

If x+y<=210/945, the symmetric common-edge cut with mass P=1/9 dominates both original factors coefficientwise: xy<=P^2 and c<=P. At alpha=1 its base is b_star=2sqrt(8)/9=0.62853936.... At the same saddle z=sqrt(8), the ratio R=C/I is 18/(1+sqrt(8))^2, so for any alpha its base is at most b_star*R^(-(1-alpha)). The singleton base is at least b0^(1-alpha)*b1^alpha, because the infimum of the product is at least the product of the separate infima, where b1=y0-p+2sqrt(p delta)=0.63406543.... The two log-affine bounds are strictly ordered at both ends: b_star/R<0.512<b0 and b_star<b1. This disposes of the remaining rectangles.

A rectangle whose one side is singleton is contained in the full singleton cut. There are only finitely many rectangles at fixed r, so their union shares the minimum rate, with all rectangles having two nonsingleton sides strictly subleading. No new theorem about the underlying graph-splicing problem outside this matching interface is asserted.
