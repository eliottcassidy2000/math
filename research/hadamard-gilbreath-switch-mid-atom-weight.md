# Half of the switch atom preserves the raw tail's even orders

[Cutting at the exact moving switch](https://github.com/eliottcassidy2000/math/blob/03f5efbfd6835a8ff8ed122d47be1a18b27be3ec/research/hadamard-gilbreath-moving-switch-restores-even-tail.md) restores even orders after the boundary slope and height have been subtracted. For the **raw** signed curvature tail one can instead keep the boundary, and count exactly half of the switch atom. The resulting tail still has only even-order powers. The full atom jump has only odd-order powers. This distinguishes a boundary convention from moving or smoothing the optimizer.

Set n=k+1/2, h=1/n, D_*=s(n+v_0(h)), and f(U)=U^(-p), p>0. Let T_open and T_closed be the integrals of f against mu=dG' above D_* excluding and including its atom, respectively. Define T_mid=(T_open+T_closed)/2 and J=T_closed−T_open. Then, with alpha=−s² Delta''(s)/2 and eta=s Delta'''(s)/(3 Delta''(s)),
```
J = 2 alpha s^(-p−1) n^(-p−1) [1 + O(n^(-2))],
T_mid = alpha s^(-p−1) n^(-p−2) [B(p) + O(n^(-2))],
B(p) = (p+1+2 eta)/4 − p(p+1)/(12(p+2)).
```
The brackets each have expansions in even powers of 1/n. The unique fraction of the atom that makes the raw tail exactly zero is therefore
```
t = −T_open/J = 1/2 − B(p)/(2n) + O(n^(-3)),
```
with only odd corrections to 1/2. In particular the balanced convention includes slightly less than half of the atom for the Gaussian atlas: the [switch constant](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) C≈−0.302825 gives eta=−8C−1>0, and for eta≥0 the displayed B(p) is positive. With no numerical assumptions on eta the formula and parity still hold.

## Derivation

Using the branch labels L,R and differentiating with respect to v, the reflected identity H_L(−h,−v)=−H_R(h,v) becomes H_{L,v}(−h,−v)=H_{R,v}(h,v). The switch v_0 is odd, so the mean of the two slopes there is even in h, and their difference is odd. The switch height is odd, since at the switch the branches agree. The factor (1+h v_0) is even. Now
```
T_mid = R(D_*) + f(D_*) mean(H'_left,H'_right) − f'(D_*) H(D_*).
```
Here R has only even orders in n. In the slope term a factor n^(-p) multiplies an even analytic series with no constant term. The height term multiplies an odd analytic series by n^(-p−1). This proves the raw half-atom parity. The jump is f(D_*) times the slope drop and therefore uses the odd powers only.

For the first coefficient, differentiate the local branch expansion at v_0=C h+O(h³): the two v-slopes divided by alpha are ±h + (2C+1/2+3eta/4)h²+O(h³). With C=−(1+eta)/8 their mean is (1/4+eta/2)h²+O(h⁴). The height starts at alpha h/4 and R(D_*) starts at −alpha s^(-p−1)p(p+1) n^(-p−2)/(12(p+2)). Substitution gives B(p). This is an exact symmetry of the Gaussian-model analytic branches, not a statement about a prime-data atom.
