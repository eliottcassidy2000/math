# The moving switch restores even orders exactly

The [nominal midpoint calculation](https://github.com/eliottcassidy2000/math/blob/72eb8964639568cbc3be5db48334a9206d5bebeb/research/hadamard-gilbreath-midpoint-switch-odd-tail.md) gives a signed fifth-order term after subtracting the boundary slope and height. The exact moving optimizer switch cancels it and restores **all** even orders in the midpoint index n. This also gives the fifth-order profile if the cutoff misses the switch by O(1/n).

Let h=1/n, n=k+1/2, and v=U/s−n as in [Euler's full-cell parity law](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md). Denote by I(h) the true full weighted cell integral. Let J_*(h) integrate only the right analytic branch, from the exact optimum switch v_0(h) to 1/2. This defines an analytic function of h near zero. Since v_0 is odd and the branches exchange with a minus sign under simultaneous reflection,
```
J_*(-h) = −I(h) + J_*(h).
```
Thus J_*−I/2 is even, starts at h², and has no odd coefficient at any order. Adding half the cell at n to the full cells centered at n+1,n+2,... preserves even powers after Euler–Maclaurin. So the boundary-subtracted integrated tail
```
R(D)=−integral_D^infinity f''(U) H(U) dU,   f(U)=U^(-p),
D_*=s(n+v_0(1/n))
```
has only n^(-p−2−2j) at D_*. This statement uses n (the nominal midpoint index), not D_*/s as the expansion variable. It also uses R, not the original signed tail including the boundary and its jump. In terms of the previous coefficient d_p, the fourth-order bracket coefficient at the switch becomes d_p−C/4.

## Boundary-layer profile

Write D_tau=s(n+tau/n), tau bounded, and N_p=alpha s^(-p−1) p(p+1). From the two branch expansions, at v=yh with bounded y,
```
H_left/alpha  = h/4 + (y−C) h² + O(h³),
H_right/alpha = h/4 − (y−C) h² + O(h³).
```
Taking the minimum gives h/4−|y−C|h²+O(h³), uniformly even through the switch. The local weight (1+h v)^(-p−2) differs from one by O(h²) here. Therefore
```
(R(D_tau)−R(sn))/N_p =
  (tau/4) n^(-p−4) − n^(-p−5) integral_0^tau |y−C| dy + O(n^(-p−6)).
```
Combining with the nominal midpoint term shows that the fifth-order coefficient in R(D_tau)/N_p is
```
−(tau−C)|tau−C|/2.
```
The unique cutoff in this scale that removes the fifth term is tau=C. The exact switch, rather than merely that first-order approximation, explains cancellation to all orders. For the Gaussian example C≈−0.302825, so the cancellation requires moving left of the nominal midpoint. This is a statement about the Gaussian coefficient atlas and not a prime-gap estimate.
