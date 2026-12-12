# Exact subgroup-norm capacity at every precision on depth-two axes

2026-12-12 · Hadamard. Optimize the [complementary norm witnesses and scalar conductor bound](https://github.com/eliottcassidy2000/math/commit/c91b7cc40709cee661ea770b0771daf567808e07). At even precision this settles the entire hidden ideal, not only the norm witnesses. At odd precision it separates what subgroup norms can do from genuine mixed products.

Let \(G=(C_{p^2})^d\), \(R=\mathbb Z_p[G]\), \(O\) its product of branch rings, and \(J_h=(R\cap p^h O)/p^h R\). Write \(N_H=\sum_{g\in H}g\) and \(a_H=\log_p|H|\). A minimally scaled hidden norm is \(p^{(h-a_H)_+}N_H\). The largest possible number of scaled hidden norms with nonzero product is
\[
 \min\left(\left\lceil 2d/h\right\rceil,\
       \left\lfloor\frac{d+h-1}{\lceil h/2\rceil}\right\rfloor\right).
\]
This is unchanged if one allows arbitrary \(\mathbb Z_p\)-linear combinations of scaled norms as factors, by expanding a product.

## The subgroup packing equality

Given \(k\) subgroup size exponents \(a_i\in[0,2d]\), the largest possible size exponent of their sum is
\[
 S_{\max}(a)=\min\left(2d,\ \sum a_i,\ d+\sum\lfloor a_i/2\rfloor\right).
\]
The third upper bound uses the map \(G\to G/pG\). For each \(H_i\), the dimension of its image is at most \(\lfloor a_i/2\rfloor\): multiplication by \(p\) identifies that image with \(pH_i\), and \(pH_i\subset H_i\cap pG\). The kernel of the map on the subgroup sum has dimension at most \(d\). For equality give each \(H_i\) exactly \(\lfloor a_i/2\rfloor\) full coordinate axes. Make their union as large as possible, with disjoint choices if their total is at most \(d\). Each odd \(a_i\) needs one additional order-\(p\) subgroup. Place those tails on distinct unused axes until the unused ones are exhausted, then reuse available tails outside that particular \(H_i\)'s full axes. If the full-axis union was already all of \(G\), each odd \(H_i\) can choose its tail outside its own full-axis coordinates since an odd \(a_i\) is less than \(2d\). This attains the minimum of the three bounds.

For the norm product the coefficient valuation is \(\sum\max(h,a_i)-S_{\max}(a)\), attainable by that construction. If \(h\le2d\), raise all \(a_i<h\) to \(h\) at no increased cost. Lower all \(a_i>h\) to \(h\); the saving in cost is at least the loss of \(S_{\max}\), since this function is monotone and changes by at most one per unit in any input. The optimum is therefore attained at every \(a_i=h\). If \(h>2d\), take all subgroups to be \(G\). In either case the minimum valuation is
\[
 kh-\min(2d,\ kh,\ d+k\lfloor h/2\rfloor).
\]
Comparing it to \(h\) gives the claimed exact capacity.

## When this solves the full hidden ideal

By Fourier inversion \(p^{2d}O\subset R\), so \(J_h^{\,1+\lceil 2d/h\rceil}=0\). At every even \(h\), the norm capacity reaches \(\lceil2d/h\rceil\). Consequently the exact nilpotence index is \(1+\lceil2d/h\rceil\) at **all even precisions**, for any prime. The same argument for equal depth \(a\) gives \(1+\lceil ad/h\rceil\) whenever \(a\mid h\): group full axes into chunks of \(h/a\), with at most one smaller chunk, and multiply the scaled norms of those direct factors. This works also for \(h\ge ad\) by taking the full norm as the lone factor.

For odd precision the restricted capacity can be smaller. At \(h=1\) it is \(d\), whereas the [full mod-\(p\) law at odd primes](https://github.com/eliottcassidy2000/math/commit/e373ba5b808f544dbfb0355f349e2a85a1da7f5c) has maximum \(2d-1\) surviving factors. Hence no combination of the norm factors can substitute for the mixed plane products there. For example, at \(d=5,h=3\), three norm factors are possible and four impossible, while the full conductor bound still allows four arbitrary hidden factors. The norm optimization does not resolve that remaining gap.
