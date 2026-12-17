# Five power moments determine a four-site Gilbreath shape

In the [full polynomial apex model](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md), a four-site increasing shape is guaranteed to be identifiable from a sufficiently long jet. The general Vandermonde bound there gives degree seven. **Degree five already suffices for every four-site shape. Degree three does not.** The worst-case answer is thus four or five; the result does not assert degree-four uniqueness.

## Four-site signed coefficients

Normalize each shape to (0,a,b,c), with 0<a<b<c. The first adjacent differences have their fixed positive sign. Of the two second differences, retain their formal eventual signs s,t∈{±1}; their unscaled stencils are the two adjacent translates of (1,−2,1). Before the final overall sign, subtraction gives
```
(−s, 2s+t, −s−2t, t).
```
The coefficients are therefore, up to global sign, either (−1,3,−3,1) or (1,−1,−1,1). Ties are handled by the first nonzero higher moment, with the same alternatives. No coefficient vanishes, in agreement with the dyadic theorem.

## Why five moments suffice

If the coefficients at zero agree in two signed apex measures, their difference is supported on at most six sites. Equality of moments 0 through 5 forces that difference to vanish by Vandermonde (moment zero is already zero on any apex measure).

If the coefficients at zero differ, reverse the sign of the difference if needed so its coefficient at zero is +2. Then its three nonzero coefficients from either input, after taking the subtraction sign into account, are one of
```
(−3,+3,−1) or (−1,−1,+1).
```
Thus the difference has at most three positive sites counting zero, and at most four negative ones; its first site is positive. It cannot alternate on seven sites: alternation with seven starting positive would need four positive sites. If only six or fewer sites remain, use Vandermonde as before. With seven, a vector whose first six power moments vanish would have to be proportional to the reciprocal Vandermonde weights (1/\prod_{y\ne x}(x-y)), which alternate signs. This follows from the leading-coefficient formula in Lagrange interpolation. Contradiction. Hence the moments through degree five determine the measure, whose support is the original four offsets.

Equivalently, a degree-five translated apex considered as an eventual polynomial identifies the four-site block. Its polynomial in P has degree at most four, so *five distinct stable translates* of x^5 also suffice to determine the needed coefficient vector. This is a query model with translated observations available, not a reconstruction from one actual unshifted prime measurement.

## Cubic counterexample

The two offset lists
```
(0,4,19,39),  (0,15,35,44)
```
have signed measures with coefficient vectors (1,−3,3,−1) and (−1,1,1,−1), respectively. Both have first three moments **(6,−486,−38934)**. Their fourth moments are −1923246 and −2196846, so the leading discrepancy is at degree four. As a result, every polynomial of degree at most three gives the same eventual apex for these different shapes. This is a formal example; multiplying all offsets by 30 makes each tuple admissible, but does not prove realization by consecutive primes.

```js
const X=[[0,4,19,39],[0,15,35,44]],W=[[1,-3,3,-1],[-1,1,1,-1]];
const J=X.map((x,r)=>Array.from({length:4},(_,i)=>x.reduce((s,y,j)=>s+W[r][j]*y**(i+1),0)));
if(J.map(a=>a.slice(0,3).join()).some(z=>z!=="6,-486,-38934")||J[0][3]===J[1][3])throw Error("jet");
```

The moment comparison is related to the [marked Witt determinant observation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2e7f1304ad78334939c9699aab9a855b14f09a72/sources/project11-mobius-same-profile-pairs-sharp-depth-and-probe-budget.md), but here a low-degree bound improves only after using the allowed *signed* coefficients. The [alternating phase in the Mondrian gap problem](https://github.com/eliottcassidy2000/math/blob/bba8894e2a383989d72be138ef6875f130e1a200/research/mondrian-two-prime-rounding-superadditive-merged-gaps.md) is another case where a sign list that ignores its order is insufficient. This is a finite observer theorem, not a prime-2 wall argument.
