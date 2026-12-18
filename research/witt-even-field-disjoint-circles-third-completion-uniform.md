# Even-order disjoint circles have one third-completion count

In the Miquelian inversive plane of even order Q≥4, every disjoint pair has exactly
```
Q−3 + (Q+1)(Q−4)²/4
```
projective third-circle completions. Compare the [odd-order answer](https://github.com/eliottcassidy2000/math/blob/527148f7d61fb6a3b926ef792a43105f84f40781/research/witt-three-disjoint-circles-exact-pair-completion.md), which adds +(Q+1)/4 or −(Q+1)/4 according to a square class. The even case is genuinely uniform, rather than just a formal substitution of zero for a quadratic character.

## Pair normalization in any characteristic

Write the circles as the isotropic lines of two nonsingular Hermitian forms H and K over F_(Q²). This model is precisely the projective norm-circle and trace-line model: the diagonal coefficients lie in F_Q, and completing the norm square gives N(z−c)=r if the first diagonal coefficient is nonzero; otherwise the equation is a trace line. The operator T=H^{-1}K is self-adjoint for H and its characteristic polynomial has coefficients in F_Q, because T is similar to its conjugate transpose. Thus its eigenvalues lie in F_(Q²). A non-base-field eigenvalue forces its eigenline to be H-isotropic by self-adjointness, hence also K-isotropic. A repeated base-field eigenvalue with nontrivial Jordan block likewise gives an isotropic eigenvector v=(T−λ)w, by pairing this expression with v. A scalar operator gives equal circles. Disjointness therefore forces distinct eigenvalues in F_Q; the eigenlines form an H-orthogonal anisotropic basis giving the diagonal pair. In coordinates the pair consists of N(z)=1 and N(z)=t for t≠0,1 (rescale one coordinate using norm surjectivity).

## Two binary trace tests

For an affine circle with equation N(z−c)=r, take d=N(c)≠0 and y=d+r. Its intersection with N(z)=a has relative trace (a+y)/d and norm a/d. When y=a the trace is zero and the circle is tangent. Otherwise the candidate quadratic has two distinct base-field roots iff the absolute trace of ad/(a+y)² from F_Q to F₂ is zero. Precisely in that case there is no intersection, because the two roots are not a conjugate pair over F_Q. Thus the rules for being disjoint from both a=1,t are two homogeneous F₂-linear constraints on d. They are independent unless 1/(1+y)²=t/(t+y)², equivalent to y²=t. Its unique solution is distinct from 1,t and yields only one constraint. Before excluding d=0 and r=0, the total number of (d,y) is
```
S=(Q−3)Q/4+Q/2=Q(Q−1)/4.
```
For d=0 the allowed y are all except 1,t. For r=0 (so d=y) the trace tests hold for every y≠1,t, since ay/(a+y)² equals u²+u for u=a/(a+y). Their overlap is (0,0). Therefore with Q+1 centers per nonzero norm and Q−3 extra concentric circles, the affine count in this normalized chart is Q−3+(Q+1)(S−2Q+5).

A trace line Tr(kz)=v meets each circle when v=0. For other v, normalize N(k)=1, possible uniquely in each of the Q+1 projective directions since squaring is bijective on F_Q*. The two disjointness tests become absolute traces of 1/v² and t/v² being zero. They are independent; hence Q/4−1 nonzero values of v work per direction. Adding the trace lines proves the formula.

Multiply by the number Q²(Q²+1)(Q−1)(Q−2)/4 of projective disjoint pairs and divide by three to count projective triples. Multiply further by (Q²−3Q−2)/(Q²+1) for triples missing a named infinity, by point transitivity. At Q=4 this gives 136 projective triples and 16 affine triples. The same residual zero constraints as in the odd-order proof turn the affine count into a three-circle Hasse extremizer count in the separated-field range. This is local and does not supply cross-prime gluing.
