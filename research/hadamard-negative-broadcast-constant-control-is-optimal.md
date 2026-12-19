# A constant field is optimal for the negative-correlation spine control

[Shannon's periodic-control reduction](https://github.com/eliottcassidy2000/math/blob/291182d5d61ce765b16213fa9c132e85cdbc03d0/research/shannon-negative-broadcast-worst-history-periodic-control.md) identifies the worst-history log rate with a supremum over periodic fields in the limiting physical side interval I=[a,b]. For homogeneous negative-correlation binary channels the optimization has an exact answer: **a constant control always maximizes the rate.** Period two and longer periods cannot help.

Write φ for the decreasing edge log-odds map, r(x)=|φ'(x)|, and x_* for the unique peak of r. Define g(x)=x−φ(x), and let e_* be g(x_*) clipped to I. Then the exact worst-history exponential base is
```
r(g^(-1)(e_*)).
```
If the free tilt is compatible with I this gives ρ. Otherwise it gives the fixed point of the nearer endpoint control in g-coordinates and supplies the exact strictly smaller base. This is a supremum over possible transcripts, not a probability or sampling threshold.

## Proof

For a positive binary kernel of nonzero negative determinant, differentiation gives
```
r(x)=C/(A exp(x)+B+D exp(−x)),   A,B,C,D>0.
```
Hence H=log r is strictly concave. Since φ' = −r, g'=1+r and g''=r'=rH'. Therefore the reward expressed in control coordinates, J=H composed with g^(-1), is strictly concave too:
```
J''(g(x)) = [H''(x)(1+r(x)) − r(x)(H'(x))²]/(1+r(x))³ < 0 .
```
This sign is specific to the decreasing map; no analogous inference from H alone is needed for the positive case.

A feasible periodic orbit satisfies x_j=e_j+φ(x_(j−1)). Sum around a period to get
```
average g(x_j) = average e_j in I.
```
Jensen then makes its mean log reward at most J(average e_j), which is no greater than J(e_*). The constant control e_* has a unique fixed point (φ contracts), and reaches equality on the corresponding constant orbit. By Shannon's realization/reduction, its rate is therefore the exact optimum for actual leaf transcripts. Strictness also shows that no nonconstant periodic *state* can tie.

The same bound works for a single finite control word with an explicit boundary receipt: average g(x_j) is average e_j plus (φ(x_0)−φ(x_N))/N. Thus Jensen bounds each word by the same clipped optimizer with an O(1/N) mean-log correction for bounded states. This avoids a gridded search over control words: only the scalar limiting interval and a fixed point equation remain.
