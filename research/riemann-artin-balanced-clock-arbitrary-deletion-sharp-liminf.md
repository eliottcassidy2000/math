# Arbitrary balanced-clock deletions: sharp order and lower-envelope constant

Let M_n=binom(n,n/2) for even n. Let B_n be the maximum number of **individual** states that can be deleted in every complement-closed batch while still allowing worst-cut leakage 1/(n−1) at the balanced singleton horizon. (Equivalently take B_n even; a complementary pair counts twice.) Then
```
B_n = Θ(M_n/n),
liminf over even n of n B_n / M_n = 1,
and limsup over even n of n B_n / M_n ≤ 2.
```
The order and the lower envelope are sharp; convergence or a sharp upper envelope is not claimed.

Indeed [Weil's L² hypercontractive repair](https://github.com/eliottcassidy2000/math/blob/3c0b2ec029d58063fad4f3aeee66a8fa60686cf3/research/weil-balanced-clock-slice-hypercontractive-deletion-guarantee.md) gives B_n≥cM_n/n for any fixed c<1, up to the harmless parity rounding, eventually for all n. The [forced Walsh cell](riemann-artin-balanced-clock-deletion-obstruction-walsh-cosets.md) with d=ceil(log₂ n) named all-equal ports gives a forbidden complement-closed batch of size 2 binom(n−d,n/2−d). Its normalized size is
```
n·2 binom(n−d,n/2−d)/M_n
 = n·2^(1−d) ∏_(j=0)^(d−1) (1−2j/n)/(1−j/n).
```
The prefactor lies in (1,2], and the product lies in [1−O(log²(n)/n),1]. For the lower endpoint use n=2^j+2: then d=j+1, and the prefactor n·2^(−j) tends to one. The whole deleted cell is inadmissible, so B_n is strictly less than its size. This proves the claimed liminf by squeezing. At a power of two this particular upper construction only supplies coefficient close to two, because equality in 2^(d−1)<n matters in proving the forced cell has positive mass.

The two arguments use different features of the same finite register: the repair controls all arbitrary batches uniformly in L², while the obstruction deletes a whole family that Fourier inversion forces to carry positive mass. This is not a statement about arithmetic Artin spectra.
