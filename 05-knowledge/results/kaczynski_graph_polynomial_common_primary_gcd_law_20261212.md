# Shared primary factors of two random graph adjacencies

Extend [Euler's half-characteristic polynomial law](https://github.com/eliottcassidy2000/math/blob/efb5765c4b76ae973bc866496e745e78e2fc0b71/05-knowledge/results/euler_graph_half_characteristic_euler_product_20261212.md) and [Hadamard's prescribed-polynomial primary sampler](https://github.com/eliottcassidy2000/math/blob/7f0d62266fda6a98ff688a5efaad4340b6e5a1b2/05-knowledge/results/hadamard_graph_spectrum_conditional_primary_coupling_20261212.md). Take independent labeled graphs with half-polynomial degrees m and n and let G be the monic gcd of their two half-characteristic polynomials over F2. The two graph-order parities do not affect this law.

As m,n grow, the **whole polynomial** G converges in total variation to an independent-prime product with exponentially small error: for each ε>0, the error is O_ε(2^(-(1/2−ε) min(m,n))). Two limiting observables are:
```
Pr(G=1) = 0.3875956...,
Pr(deg G = h) = C 2^(-h) + O_R(R^(-h))   for every 2<R<4,
C = 0.6632578... .
```
The second line is the large-h law *after* taking the limit in graph size; the total-variation estimate also controls the finite-size absolute error. Two independent uniform monic polynomials have limiting coprimality 1/2; the graph corrections change that constant, but leave the simple pole controlling the degree tail.

## Local factors

At an irreducible p of degree d put t=2^(-d), q=t², P_a(q)=product_(i=1..a)(1−q^i), and c_d=product_(i≥0)(1−t q^i). The limiting marginal multiplicity has weights c_d t^a/P_a(q). Write U_k for its tail at k, so Pr(v_p(G)≥k)=U_k². The whole limiting polynomial exists almost surely by the union bound, since U_1=O(2^(-d)) and there are at most 2^d degree-d irreducibles.

Coprimality is product_p(1−U_1²). With w=z^d the degree factor is
```
F_p(w)=1+(w−1) sum_(k≥1) U_k² w^(k−1).
```
Uniformly in k≥1 and d≥1, U_k/t^k=1+O(q): the cumulative geometric denominator contributes 1/(1−t), canceled by c_d up to 1+O(t q), and every P_a(q) lies between 1−q/(1−q) and 1. Therefore U_k²=q^k(1+O(q)). Put B_p(w)=(1−qw)F_p(w). On each closed disk |z|≤R<4 the resulting product B(z)=product_p B_p(z^deg p) converges normally, since
```
B_p(w) = 1−q + (1−qw)(w−1) sum_(k≥1) (U_k²−q^k) w^(k−1).
```
The error is O_R(q²(1+|w|)) and the factor 1−q is summably close to one. By unique factorization the removed geometric factors give 1/(1−z/2). Thus the degree generating function is B(z)/(1−z/2), with B(2)>0 from its positive convergent factors. Remove this pole and use Cauchy's bound on each 2<R<4, giving C=B(2). This also gives Pr(deg G≥h)=2C·2^(-h)+O_R(R^(-h)).

## Finite-size convergence for the whole labeled polynomial

Let e_H denote the basis vector indexed by a monic polynomial H; multiply by e_H e_J=e_(HJ) and use the norm sum_H |a_H| R^deg H for R>1. This is a weighted l1 Banach algebra. For u,v keeping track of the two graph degrees form the product over p of
```
K_p(u,v)= (1−u^d)(1−v^d)
    · sum_(a,b≥0) u^(da) v^(db) e_(p^min(a,b)) / (P_a(q) P_b(q)).
```
On |u|,|v|≤r with 1/2<r<1/sqrt(2), choose R>1 with 2r²R<1. The prime product K converges absolutely in this norm: replacing the e term by 1 costs O((R r²)^d) using the geometric min-tail sum, while the resulting independent local factor differs from 1 by O((r/4)^d) by the any-multiplicity factor from Euler's law. Summability follows from the degree-d prime bound.

The exact finite law is coefficient [u^m v^n] of K(u,v)/((1−2u)(1−2v)), multiplied by 2^(-m−n) P_m(1/4) P_n(1/4). This is the rectangular Taylor partial sum of K at (1/2,1/2) multiplied by the two P factors. The norm of the omitted terms is O((2r)^(-min(m,n))) by the two-variable Cauchy estimate, and replacing both P factors by their limits costs O(4^(-min(m,n))). The limit is exactly the independent-prime product identified above, by evaluating the normalized local laws. Let r approach 1/sqrt(2) to obtain the claimed TV rate (in fact in some norm weighted by R^deg G).

For actual characteristic polynomials rather than their halves, the shared polynomial is X^min(epsilon_1,epsilon_2) G². If one also samples the local rational shapes at the common primaries, Hadamard's rejection rule adds at most 4^(-m) and 4^(-n) in the even-order slots, uniformly in the two prescribed polynomials; this observation does not treat the physical shapes as independent without that correction.

## Numerical product check

The script multiplies by degree groups, with the uniform baseline product 1/2 removed first to stabilize the numerical error. Numbers quoted above are rounded.

```js

function degCount(d){let a=2**d;for(let i=1;i<d;i++)if(d%i===0)a-=i*degCount(i);return a/d;}
function data(){
 let lc=0,lB=0;
 for(let d=1;d<=16;d++){
  const t=2**(-d),q=t*t,I=degCount(d),w=1/t;
  let c=1;for(let i=0;i<80;i++)c*=1-t*q**i;
  function R(k){
   let P=1;for(let i=1;i<=k;i++)P*=1-q**i;
   let v=0,f=1;for(let x=k;x<k+80;x++){v+=f/P;P*=1-q**(x+1);f*=t;}return c*v;
  }
  lc+=I*Math.log1p(-q*(R(1)**2-1)/(1-q));
  let delta=0,f=q;for(let k=1;k<=80;k++){delta+=(R(k)**2-1)*f;f*=q*w;}
  lB+=I*Math.log1p((1-q*w)*(w-1)*delta/(1-q));
 }
 return [Math.exp(lc)/2,Math.exp(lB)/2];
}
console.log(data());
```
