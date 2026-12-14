# Three long cycles suffice for sparse generic stabilizers in all degrees

The [even quadratic sparse argument](https://github.com/eliottcassidy2000/abstract-structures/blob/8aa3cbd97478316c06e529f403030fc51d656e6b/cards/marked-ray-escape/sparse-quadratic-obstructions.md) keeps the conjugate of the forced involution as a witness. A trace-pair bound works for **all characteristics and bounded norm orders**, not only unipotent involutions. In the special even quadratic case [two cycles suffice](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md); no two-cycle assertion is made here.

Fix extension degree n≥2 and norm order b≥2. Let s grow through prime powers admitting the norm class in PGL₂(F_s), and write Q=s^n. Let F be a corresponding semilinear return, h=F^n, L=nb, and select m≥3 full length-L F-orbits uniformly, leaving all short orbits out (or selecting any fixed bounded-size short part). For fixed n,b,m the probability that the bank's linear stabilizer is larger than <h> is
$$
 O_{n,b,m}(Q^{1-m/2}).
$$
A bound for the size of the prescribed short part can also enter the constant. Hence this sparse regime already gives exact minimal extension multiplier for a typical bank.

## Reduce the witness list from Q³ to Q

Let N_G(<h>) be the normalizer in PGL₂(F_Q). Its size is O_b(Q). For semisimple h this follows by preserving its two eigenlines (possibly over a quadratic extension). For unipotent h a projectivity normalizing it fixes its unique eigenpoint; in an affine chart the centralizer consists of translations, and conjugation has at most |Aut(<h>)| possibilities. If there is an additional linear symmetry u in this normalizer, use u itself as witness.

Otherwise some symmetry sends h to a conjugate v=u h u^−1 outside <h>. Use v as the extra witness. Both h and v preserve the bank, hence so does hv. A nonidentity projective transformation has at most two eigenpoints; every point not an eigenpoint has orbit length equal to its projective order. This follows by diagonalization, or by the translation form in the unipotent case. Since the bank has at least three sites, ord(hv) is at most the bank size K. Thus K is bounded for the fixed-size assertion.

Choose a matrix H lifting h; choose lifts V of its conjugates with the same trace and determinant as H (conjugate H by actual matrices). The constraint ord(hv)≤K permits O(K²) possible values of (tr(HV))²/det(HV): over an algebraic closure the eigenvalue ratio has order at most K, and for a unipotent or scalar element this invariant is just 4. As det(HV)=det(H)² is prescribed, there are O(K²) possible traces tr(HV).

For each trace value, tr(V) and tr(HV) give independent linear equations, since H is nonscalar and the matrix trace pairing is nondegenerate. The determinant is nonconstant on their affine two-plane. Over the algebraic closure, diagonalize H if it has distinct eigenvalues: the two diagonal entries of V are fixed, and the off-diagonal product varies. If H is not semisimple, put H in Jordan form: the lower-left entry and the sum of diagonal entries are fixed, while the determinant has a nonzero quadratic term in one diagonal variable. Thus a degree-two polynomial equation gives at most 2Q possibilities over F_Q, including nonsplit H, by the polynomial zero bound. The total relevant witness list has size O_(b,K)(Q), not O(Q³). Counting matrices rather than projectivities only overcounts.

## Sparse cycle choices against one witness

For any witness v outside <h>, only O_(n,b)(√Q) sites can be mapped by v into their own F-orbit. Compare v with each of the L powers of F: the comparisons with nonzero field part have at most s^gcd(n,j)+1 fixed sites (normalize any three fixed points), and the ordinary comparisons have at most two. By the [full coset formula](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md) there are also only O_(n,b)(√Q) sites on short cycles.

Join two long cycles when v maps a site from one into the other. A union of selected cycles invariant under v must be a union of components; additional constraints involving short cycles may be ignored for an upper bound. Only O_(n,b)(√Q) components are singletons: such a cycle must supply a site mapped into itself or to the short part. All other components consume at least two chosen long cycles. For fixed m, counting m-cycle selections with j singleton components and at most (m−j)/2 nonsingletons gives O_(n,b,m)(Q^(m/2)). Unrestricted choice gives Θ_(n,b,m)(Q^m), because there are Q/L+O(√Q) long cycles. Take the union bound over the compressed witness list to obtain the stated error. In particular three chosen long cycles give an error O(Q^−1/2), in every characteristic.

## Arbitrary repair heights already occur on sparse banks

When the linear stabilizer is exactly <h>, all lifts preserving the bank are h^t F and their n-th powers are h^(1+nt). The smallest possible norm order is
$$
 b_{\mid n}=\prod_{\ell\mid n}\ell^{v_\ell(b)}.
$$
Indeed exponents 1+nt are units at primes dividing n; at all other primes of b, one can annihilate the whole prime-power factor by a single CRT choice of t. By the [containing-extension criterion](https://github.com/eliottcassidy2000/math/blob/b91f77187818926f6139394558a56a9a34026144/research/hardy_projective_descent_exact_repair_degree_F25_20261214.md), a multiplier u repairs one of the lifts exactly when that lift's norm order divides u. Thus for these generic sparse banks the multipliers that work are **exactly the multiples of b_(|n)**. Consequently one can realize arbitrarily large fixed power-of-two repair multipliers with quadratic odd-field banks using only three full cycles (size 6b for norm order b a power of two). For example, one may let the odd subfield size tend to infinity through powers congruent to 1 mod b and take a split element of order b. This is an existence and typicality statement, not a claim of optimal bank size.

The finite replay checks the two-trace determinant bound on 110 nonempty buckets for small split, nonsplit and unipotent examples.

```javascript
function audit(){
 let buckets=0,max=0;
 for(const p of [2,3,5,7,11]){
  const mod=x=>((x%p)+p)%p;
  const tr=([a,b,c,d])=>mod(a+d),dt=([a,b,c,d])=>mod(a*d-b*c);
  const prod=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)];
  const P=[];
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)P.push([a,b,c,d]);
  for(const H of [[1,1,0,1],[0,1,1,0],[1,0,0,2%p],[2%p,1,1,0]].filter(H=>dt(H)&&!(H[1]===0&&H[2]===0&&H[0]===H[3]))){
   const A=new Map();
   for(const M of P)if(dt(M)===dt(H)&&tr(M)===tr(H)){
    const u=tr(prod(H,M));A.set(u,(A.get(u)||0)+1);
   }
   for(const [u,v] of A){if(v>2*p)throw Error([p,H,u,v]);buckets++;max=Math.max(max,v);}
  }
 }
 return {buckets,max};
}
console.log(audit());
```
