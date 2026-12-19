# Typical Rule 150 active-lane counts grow strictly below the Fibonacci mean

The [Fibonacci average](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) and [second moment](https://github.com/eliottcassidy2000/math/blob/804a1f8d641db0d6ee5cd424f16b10d449b6614d/research/rule150-active-lanes-second-moment-and-moment-transfer.md) are not just different moments. For n uniform below 2^k, there are absolute constants η,c>0 for which
```
Pr(M(n) ≥ φ^k e^(−ηk)) = O(e^(−ck)),  φ=(1+sqrt(5))/2.
```
Therefore almost all distances have exponentially less activity than the mean. A vanishing fraction of distances carries asymptotically the whole mean.

**Proof.** Write (x,z,y)=(M(n),J(n),M(n+1)), where J is the adjacent Fibonacci-polynomial XOR weight. Its two child maps are
```
F_0(x,z,y)=(2x,x+y,z),   F_1(x,z,y)=(z,x+y,2y).
```
Use the positive linear weight W=x+y+z/φ. A fair step multiplies its conditional mean by φ, and the difference between the two possible W values equals 2(x−y). This builds a nonnegative martingale W/φ^k along the uniform binary address.

For a fixed s in (0,1), the mean of W^s after three steps is at most (φ³W)^s by strict concavity. In fact it is strictly less for every nonzero nonnegative initial state. If all eight final weights were equal, averaging descendants would force equal child weights at each earlier branch too. At the root this requires x=y. At its children it then requires z=2x. But one of the resulting child states is (2x,2x,2x) and its own zero-child is (4x,4x,2x), which has unequal endpoint entries whenever x>0. If x=0 the previous equalities made the state zero. This disproves equality in all cases. (At depth two equality really is possible from the state (x,2x,x).)

On the compact triangle W=1, continuity now gives a uniform factor ρ_s<1 in the three-step bound. Conditioning successively on triples of address digits, and using the one-step concavity bound on leftover digits, yields
```
E[W_k^s] ≤ W_0^s φ^(sk) ρ_s^floor(k/3).
```
The singleton seed starts at (0,1,1) and x≤W. Markov gives the claim with η=−log(ρ_s)/(6s), for example. The contribution below φ^k e^(−ηk) is at most that threshold; the exact mean is asymptotic to a positive constant times φ^k. Thus the exceptional distances supply asymptotically the entire mean.

This is a finite-block inequality for the two linear lane maps. It does not require a central limit theorem or an assumed Lyapunov exponent, and it says nothing about the center of nonlinear Rule 30.
