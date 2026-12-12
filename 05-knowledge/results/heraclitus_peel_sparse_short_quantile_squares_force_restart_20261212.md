# A sparse bank of short quantile squares forces the full Poisson peel clock

Combine [Hardy's coordinate-free quantile criterion](https://github.com/eliottcassidy2000/math/commit/cdcb0de6a8b35a875f1ce55bc0369ed59949c1ac) with the [germ rigidity theorem](https://github.com/eliottcassidy2000/math/commit/d2184377d62021053b7a9910b36a01fc8f6fffc0). There is a reduced test even before guessing the clock. Only short quantiles need be read, and one axis of each comparison square can be a single sequence of short quantiles tending to zero.

Let R_u(t) be the survival quantile at probability u of a residual on (0,t), with strictly increasing continuous CDF of full support, and jointly continuous quantile maps as in Hardy's theorem. Put R_0(t)=t. Fix δ>0 and a sequence u_i in (0,δ) tending to zero. Assume merely
```
R_(u_i)(R_v(t)) = R_v(R_(u_i)(t))
          for all i, all 0<v<δ, and all t>0.
```
Then on the whole short bank the maps are translations in one continuous strictly decreasing coordinate g: g(R_v(t))=g(t)+h(v) for v<δ. For the positive continuous Poisson peel kernel this is equivalent to full additive restart, and hence to the gamma/log or half-stable/reciprocal form. Equality for t in a dense set and for v in a dense set in (0,δ) has the same effect by continuity, provided the vanishing sequence is kept as the other axis. There is no finite-grid certificate asserted.

## 1. A sparse centralizer is already abelian

Let S be the semigroup of finite compositions of the tested maps R_(u_i), including the identity. Any map F=R_v in the short bank commutes with S. For y>x>0, approximate x from above by iterating R_(u_i) starting at y and stopping just before crossing x, as i increases. Each individual iteration decreases to zero (a positive limit would be a fixed point). Its crossing step tends uniformly to zero in [x,y]: quantile convergence to the identity is uniform on compact total intervals, by continuity and the bracketing of a full-support residual CDF. Consequently there are P_i in S with P_i(y)→x. This approximation uses no monotonicity of R_(u_i) in t yet.

It follows that every F in the short bank is nondecreasing, since F(P_i(y))=P_i(F(y))≤F(y). It is strict: in a flat interval take an interior t and a small enough tested map with R_(u_i)(t) still in that interval. Commutation would equate F(t) with R_(u_i)(F(t))<F(t).

Any two continuous increasing maps F,G commuting with S are ordered everywhere if strictly ordered at a reference total a. Below a, transport the order along the approximate S-orbit of a. Above a, if the opposite strict order held, transport that order downward to contradict the original strict inequality at a. If F(a)=G(a), compare R_(u_i)∘G strictly below F at a and let i tend to infinity; this gives G≤F. Interchange them to get equality everywhere. This reasoning applies also to maps in S.

Now approximate F(a)<a from above by values P_i(a), P_i∈S. If one agrees at a, it is already F everywhere. Otherwise these P_i are above F everywhere. For each fixed tested R_(u_j), eventually R_(u_j)∘P_i is below F at a and hence everywhere; at a this follows from continuity and R_(u_j)(F(a))<F(a). These two comparisons imply P_i(t)→F(t) for each t. For example, any subsequential limit l at t satisfies l≥F(t)>0 and R_(u_j)(l)≤F(t) for all j, giving l≤F(t). Since every short G commutes with P_i, continuity then gives G∘F=F∘G. Thus all short-short squares close.

## 2. Build the coordinate using the full short bank

Finite compositions of short maps can send any y down to any x∈(0,y): iterate one fixed short map until the next step would pass x and interpolate that final step using the full short bank and continuity in u. Denote this enlarged commutative semigroup by T. Equality of its maps at one total gives equality everywhere by downward transport and injectivity, just as in Hardy's proof.

Fix an anchor a. The evaluation F↦F(a) identifies T with (0,a] in reverse order. Composition gives a continuous associative operation, strictly ordered in each variable with endpoint identity; continuity follows from separate continuity and monotonicity in both variables. By the same [ordered associative-operation theorem](https://www.numdam.org/item/?id=BSMF_1948__76__59_0) used by Hardy, it admits a continuous strictly increasing additive parameter on this reverse order, with range [0,∞) (iterate any positive parameter). Set g(a)=0, give t<a the parameter of the map sending a down to t, and give t>a the negative of the parameter of the map sending t down to a. Bracketing anchor values gives continuity; additivity and subtraction of these parameters in the two cases give g(F(t))=g(t)+parameter(F). The construction also gives uniqueness of the short clock up to positive affine change.

For the short quantiles the resulting h(v) is continuous strictly increasing from zero. Sampling a uniform survival rank therefore gives a common increment CDF on any interval (0,h(δ')) with 0<δ'<δ. The Poisson germ theorem upgrades it to the entire restart law.

The Poisson assumption is essential for the **upgrade**, not for the sparse transport test. For generic residual kernels take R_u(t)=(1−u)t/(1+b(u)t), with b(u)=u for u≤δ and b(u)=u+(u−δ)² above δ. The short bank translates in log(1/t+1), but the two fractional-linear compositions need not agree when one rank leaves the short interval. This illustrates which part of the observation is genuinely forced by the Poisson jump law.
