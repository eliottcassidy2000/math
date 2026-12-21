# Every degree-57 pentagon residual graph is connected, flat or twisted
2026-12-21. Extends [Euler's flat spectrum](https://github.com/eliottcassidy2000/math/blob/182b53563e255606ef93b128d1d5d6ed3588b35e/research/euler-flat-moore-pentagon-residual-spectrum.md) and [squared triangle transfer](https://github.com/eliottcassidy2000/math/blob/5509f1a84443d2f6d2d43a0a79f6545ad3db6003/research/moore-pentagon-flatness-triangle-holonomy-square.md).

Assume a degree-57 Moore graph exists, mark ANY pentagon C, and use the outer shell B and remaining R of sizes275 and2970. Let D=Adj(B), A=Adj(R), M be B-by-R incidence, U be C-by-B incidence. B is a five-cycle cover with return permutation pi on55 sheets; B is a union of cycles of lengths 5l for cycle lengths l of pi. R is52-regular. The entire strongly regular adjacency matrix satisfies G²=56I-G+J, so its B,B and R,B blocks give
```
M M^T=56I-D-D²+J_B-U^T U
A M^T=-M^T-M^T D+J_(R,B).
```
The subspace W of functions with sum zero in each of the five B fibers has dimension270, is D-invariant, and is killed by U and J. Every D eigenvalue lies in [-2,2]. Hence (56-lambda-lambda²)>=50 on W, so M^T is injective there. The second identity now shows A on M^T W is conjugate to -I-D|W. The five-dimensional orthogonal complement of W in B is the quotient C5 module; its constants other than the full constant are killed by M^T, since each R vertex has exactly one neighbor in each B fiber. Thus rank M=271 and its transpose image splits as the R constant plus M^T W.

For any vector v orthogonal to that image, Mv=0 and sum v=0. The R,R block gives A²v=56v-Av, so remaining A eigenvalues are 7 and -8. Their multiplicities a,b satisfy a+b=2970-271=2699 and, using tr D|W=0, tr A=0 gives 52-270+7a-8b=0. Hence a=1454,b=1245, independent of pi.

**Full twisted spectrum, as a multiset**
```
{52} + {7^1454,(-8)^1245}
 + {-1-2 cos(2pi*j/(5l)) : l runs over cycles of pi, 0<=j<5l}
 - {-1-2 cos(2pi*j/5) : 0<=j<5}.
```
The last subtraction is legitimate because the quotient C5 is a submodule of the cyclic cover. There is no flatness assumption. The middle 270-dimensional packet lies in [-3,1], disjoint from 52,7,-8. In particular **52 is simple for every marked pentagon**, so the residual graph is always connected. In flat case pi=id, this reduces exactly to Euler's 54 copies of the transformed C5 spectrum. At degree7 the same argument fails only because the transverse 2-eigenspace gives 6-2-4=0; at the actual flat pentagon it yields the multiple residual component constants.

**Recovery theorem:** The residual graph's spectrum recovers the cycle partition of pi. Isolate the 270-dimensional packet, undo the affine transformation -1-lambda, and restore one C5 spectrum. This is the adjacency spectrum of a union of cycles of lengths divisible by5. Such a spectrum determines the cycle lengths: starting with the shortest length c, the first additional closed-walk contribution beyond unrestricted backtracking on the infinite line occurs in tr D^c, and is 2c per cycle of length c. Subtract those cycle spectra and repeat. Equivalently count primitive root-of-unity eigenvalues by decreasing order, removing their copies. Thus the residual spectral observation detects the complete conjugacy class of the pentagon return, though not its marked permutation.

This gives an exact all-pentagon diagnostic through Moore spectral geometry, automorphism marking, and cyclic transport, not an existence/nonexistence result. The contrast with the S6 branch chart is precise: the pentagon residue sees conjugacy class but cannot recover a marked sheet without further information.
