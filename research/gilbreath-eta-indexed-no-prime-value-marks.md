# The eta-square decoder needs no stored prime values when the cone is indexed

An unconditional density-one eta decoder can dispense with the [central prime values and sparse bank](https://github.com/eliottcassidy2000/math/blob/1fd38a362d6d0291c2903a2f904872d4e17abc09/research/gilbreath-eta-central-mark-density-one-square-root-pascal.md). Keep the **global start index n** of the cone, not its exact prime values. The scale is a smooth prime-number-theorem estimate, not a prime lookup.

Let X be large, ℓ=log₂ X, and 1≤B≤(log X)^A for any fixed A. Choose
```
t = floor(ℓ − (5/2) log₂ ℓ − 2 log₂ B − C)
```
with C sufficiently large and t≥1. For all but O(1/B) of starts p_n in [X,2X], every positive-depth ordinary cell in the depth-t cone can be recovered from its exact eta-square counterpart and the address n, without storing any p_j. In particular B=log log X gives density one. This is not an address-free decoder: giving only an unlabeled transformed cell is a different problem. No maximum-gap conjecture, primality oracle at query time, or prime-2 wall claim is used.

## A smooth substitute for the exact center

Put j=n+floor(t/2), L=log, and q=li^(-1)(j), with the inverse on the positive large-x branch. The [classical PNT with de la Vallée Poussin error, and its derivation from a zero-free region](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) says π(x)=li(x)+O(x exp(−c√Lx)). The ordinary main term also puts p_j and q in [X/2,4X] for all starts under consideration. Since li′(x)=1/Lx there, for each fixed D>0,
```
|q−p_j| ≪_D X/(LX)^D.
```
Thus a numerical approximation within one unit, or rounding q to an integer, suffices. The ulp or root solver for a smooth function is not a prime-value mark.

Let A_i be any original positive-depth cell and Z_i its 24-scaled eta-square counterpart. Use the exact-center certificate only as an intermediate estimate. Its first-moment proof, with an increased absolute C, bounds |Z_i−2p_j A_i|≤X/2 for every such cell outside O(1/B) of the starting indices. The constant is obtained simply by making 2^t smaller by a fixed factor; no stronger prime-spacing theorem is needed.

A second elementary first moment controls substituting q. Every prime gap belongs to at most t sliding spans p_(n+t)−p_n, and the total length of the strip is O(X), so the mean span is O(t LX) by the PNT lower bound on the number of starts. Thus outside O(1/B) of starts the span is O(B t LX). Every A_i is at most the span: the first row is at most the span, and absolute differences between two nonnegative entries bounded by M stay bounded by M. It follows that **the scale substitution is charged just once at the output**, not through t layers:
```
|Z_i−2q A_i| ≤ |Z_i−2p_j A_i| + 2|q−p_j| A_i
             ≤ X/2 + O_D(X B t (LX)^(1−D)).
```
Choose D>A+3. The second term is o(X), so the total error is strictly less than 2q for large X. Round Z_i/(2q) to the nearest even integer. (Odd-prime cones have even positive-depth rows.) The two discarded sets still have total relative size O(1/B), and both tests hold for the whole cone simultaneously.

## The corresponding all-start conditional version

Under a uniform G≤C₀(LX)² gap cap, the [central-prime maximum-gap bound](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md) bounds the top error by O(2^t G²√t). The same proof bounds every cell from the one central scale: use binomial domination by the full cone for every subcell. Here every A_i≤G directly. Substituting the smooth universal scale changes the error by o(X), so the all-start conditional depth ℓ−(9/2)log₂ℓ−O(1) is also available without prime-value marks.

This gives an operational distinction between a **marked value** and an **address**. Exact positioning still matters: removing both the anchor and the index would require a different argument. The result recovers a locally sampled array from nonlinear observations; it neither predicts those observations nor constrains the leading wall from prime 2.
