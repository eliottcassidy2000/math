# Shiu supplies real prime impulses on every fixed vertical Gilbreath wall

Let q_i be the consecutive odd primes from q_0=3, let D denote adjacent absolute differences, and let h_i=(q_(i+1)−q_i)/2. Fix a column i in (time, left-index) coordinates, so its height at time t is (D^t h)_i. Put b_i(t) equal to its parity. Subtracting one from the starting half-gaps changes only time zero and has no effect on the tail claims.

**Theorem.** For every fixed i and every dyadic block length P=2^s, s≥0, the temporal block-parity sequence
```
w_(i,P)(j)= XOR_{r=0}^{P−1} b_i(Pj+r)
```
is not eventually periodic. In particular both signs occur infinitely often on every such block scale, and every fixed wall receives infinitely many odd cells. This differs from [the existing Shiu annular result](https://github.com/eliottcassidy2000/math/commit/7423efa7834a4d16c5e5e8abf2d62e252cb0a165), which controls a finite rightmost flank as its endpoint shifts.

## Opposite prime strings under aligned dyadic decimation

Set c(n)=(q_(i+n)−1)/2 mod 2. The two colors are the classes 1 and 3 mod 4. [Shiu, *Strings of Congruent Primes*](https://doi.org/10.1112/S0024610799007863) gives arbitrarily late runs of each color of any specified length. Therefore a(j)=c(Pj) has arbitrarily late, arbitrarily long runs of both colors, for every P: a run of length PL in the unsampled tape contains L successive multiples of P. Hence a is not eventually periodic.

Write T for the binomial transform mod two, v(t)=(Tc)(t), and E for forward time shift. Reduction of D modulo two is adjacent XOR; since the half-gap parity is the spatial difference of the color, b_i(t)=v(t+1)+v(t). Sum across a block to obtain v(P(j+1))+v(Pj). Lucas gives v(Pj)=(Ta)(j), so
```
w_(i,P)=(I+E)Ta.
```
If w were eventually periodic of period L, then Ta would be eventually periodic of period at most 2L: on the periodic tail the sum of w over a period is constant, and adding two periods cancels that constant. The generating function of Ta is (1−z)^−1 A(z/(1−z)) in F2, so T preserves rationality in both directions (it is an involution), and rational series over a finite field are eventually periodic. Thus a would be eventually periodic, a contradiction.

## Finite two-run certificate for actual arrival of both signs

Fix J≥1 and let K be the least power of two at least J. Suppose that among the sampled colors a(0),…,a(N−1) there are opposite homogeneous runs of length K, both entirely at sample indices ≥2. Then the w entries from J through N−2 include both signs (provided N≥J+2; a run pair farther right can always certify this window).

Indeed, if w were constant on that whole window, write v_j=(Ta)(j). The condition forces v to agree through N−1 with an infinite sequence `u(j)+f(j)`, where u is 2-periodic from zero and f is supported on j<J. The transform Tu is supported on indices 0 and 1 (the two templates are transforms of the two point masses). The transform Tf is K-periodic, since all its column indices are below a single dyadic boundary K. By local triangularity and involutivity a would agree from 2 through N−1 with a K-periodic word, impossible with these two runs. This proof uses actual color strings; no prime-tuple realization conjecture is used.

## Transfer to the staircase

Combine the P=1 case with [binary-wall corridor retirement](https://github.com/eliottcassidy2000/math/commit/620d652bf702ac59e93de2bbac27621f61587e37) or the [sharper cap propagation](https://github.com/eliottcassidy2000/math/commit/dc108d5c07f4cda1da75f1ebd7d1ee13e357fb7b). On the actual prime triangle, if any fixed column is binary from some time T onwards, then *every column to its left is eventually binary*, regardless of starting heights there. Take as M the largest height in the finite corridor at the launch time; no uniform prime-gap cap is needed to make the qualitative conclusion. Also any eventual binary trace is necessarily nonperiodic. The missing input is a true binary wall (not merely its parity), or a sufficiently strong height bound for one. No assertion about bounded temporal zero runs or the slope 3t≤i follows here.
