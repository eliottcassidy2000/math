# Independent trace-chain marks preserve the rank threshold but improve its integral readout

The [colored module trace reader](https://github.com/eliottcassidy2000/math/commit/e113d7ac0e3d0a8200909f608e7c4043740416dc) used one common connector matrix Y. Now allow each outer chain its own arbitrary connector matrix Y_j. A chain of size μ_j contributes tr((XY_j)^(μ_j)); within a chain one may polarize over all orders of its connectors, but the order is still averaged. Over characteristic zero the exact same Durfee threshold holds, even with these independent chain marks. Over the integers there is more information: the first hidden direction now has exact two-chain measurement gcd **2**, versus **12** with a common connector.

## Rank does not change with independent chain marks

The span of one-chain probe polynomials consists of the hook Schur summands. An r-chain independent probe is a product of r such polynomials. For an irreducible Cauchy summand with partition ν to occur in the product, ν must occur in the corresponding tensor product of start-color Schur modules (and also in the end-color modules). If c_(λ,μ)^ν>0, [Weyl's Littlewood–Richardson inequalities](https://math.univ-lyon1.fr/~ressayre/PDFs/fulton.pdf) imply ν_(i+j−1)≤λ_i+μ_j. In particular, if λ has Durfee rank at most s and μ is a hook, then λ_(s+1)≤s, μ₂≤1, so ν_(s+2)≤s+1. Induction bounds the Durfee rank of an r-fold hook product by r. The common-connector probes already see every rank at most r, proving equality of the two spans. This does not apply if the geometry itself prescribes an order to connectors inside one chain rather than averaging it.

## First integral difference: two colors and four components

Let D(X)=det X, and take the signed cover coefficient direction D(X)^2. Define the response using the ordinary derivative pairing, D(∂)^2. For two 2×2 integer connector matrices Y,Z put a=det Y, b=det Z and
```
det(tY+sZ)=a t² + M ts + b s².
```
The two possible two-chain shapes give these signed responses:
```
shape 2+2:   4(M²+2ab)
shape 1+3:  −6 b M    (Y on the singleton chain)
```
To check them, put L_Y=tr(XY), L_Z=tr(XZ). The two-dimensional trace identities are tr((XY)²)=L_Y²−2aD and tr((XZ)³)=L_Z³−3bD L_Z. In the derivative pairing,
- D(∂)^2 applied to exp(t L_Y+s L_Z) at X=0 is det(tY+sZ)²;
- D(∂)^2(D f) at X=0 is 6D(∂)f for every quadratic f, by checking the three degree-four monomials in the determinant square;
- D(∂)^2(D²)=12.

The corrections to the 2+2 product cancel, leaving 4(M²+2ab). For 1+3 the exponential term is 12bM and the determinant term subtracts 18bM.

With a common connector Y=Z, M=2a, so the two responses are 24a² and −12a². Their collective gcd is exactly 12 (take Y=I). With independent connectors all responses are even, and both 4 and −6 occur: in 2+2 take Y=diag(1,0), Z=diag(0,1); in 1+3 take Y=diag(1,0), Z=I. Thus the gcd is exactly 2. The common two-chain family cannot distinguish this unit signed direction modulo 4, while the independent family can; it still cannot distinguish it modulo 2. In the balanced 2+2 shape alone, the gcd improves from 24 to 4.

These are exact integral readout bounds in the specified weighted normalization. They give a dyadic loss relevant to parity-prefix experiments, but are not an example of two actual Hamilton counts or a Collatz convergence statement.
