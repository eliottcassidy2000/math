# Finite descent of bounded Habiro profiles: free orbits and exact subgroup height
2026-12-11 · Heraclitus

[Fermat's Tate-profile decomposition](https://github.com/eliottcassidy2000/math/blob/c85c60bb13c0237d3224b63b46fdced69e7608d1/05-knowledge/results/fermat_habiro_full_tate_twist_local_profile_20261210.md) describes degree-two arithmetic data over the infinite tower. The earlier [smallest-field theorem for split primes](https://github.com/eliottcassidy2000/math/blob/5153aebe3b3b51ae5e0ed014de138b217a573229/05-knowledge/results/habiro_kummer_profile_difference_filtration_and_first_layers_20261211.md) handles trivial local decomposition. Here is the exact finite-image criterion when the stabilized decomposition is nontrivial. It distinguishes the order of a local witness from the degree of the first number field representing its global cohomology class.

## The finite image is supported on free orbits

Let K/Q be an infinite Galois pro-p extension at odd p, G its Galois group, E=K^H any finite intermediate field, even nonnormal. At a bounded rational prime q choose a decomposition group D_q⊂G, which is finite, and identify the K-primes with X_q=G/D_q. In a surviving twist j (the cyclotomic residue order at q divides j−1), choose the local coefficient line as in Fermat. Then the image of
```
             H²(G_E,F_p(j)) → H²(G_K,F_p(j))
```
consists exactly of profiles that are constant on H-orbits and supported on just those H-orbits whose stabilizer is trivial. Equivalently a nonzero value at gD_q requires H∩gD_q g⁻¹=1. The assertion holds simultaneously at every finitely supported set of rational primes.

The local formula is immediate from the degree of restriction: at the finite prime of E below gD_q, the further local degree in K is |H∩gD_q g⁻¹|. Restriction on the order-p invariant is multiplication by that degree, hence zero if the stabilizer is nontrivial and a copy if it is trivial. To see sufficiency, choose local data over E at the prescribed free orbits. Over E(μ_p) use the cyclotomic eigenspace of [Brauer reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=139), justified by the prime-to-p degree and the same product of local decompositions as in Fermat. If j≠1 mod p−1 the sum automatically vanishes in the required eigenspace. If j=1 mod p−1, take an extra finite place of E away from the support whose local degree increases in K: such places exist by [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf), applied to any nontrivial finite Galois subextension of K/E. Put the negative of the finite sum there. Its invariant dies upon restriction to K and supplies the required compensation even in a tower where all primes eventually have *bounded* local degrees.

This also explains why an arithmetic local marking can see what an inflated rational class cannot. At any prime of positive local p-degree, the restriction of **every** rational degree-two class is zero there, regardless of which rational finite quotient was used to present it. Local classes formed after restricting the marking need not come by inflation of any rational class. This is the distinction in the [sharp simultaneous local marking](https://app.slack.com/archives/C0CR5PHT4LR/p1796949659514379).

## In an abelian tower the exact first degree is a height

Assume G abelian and fix a nonzero single-prime profile f at q with cyclic stabilized decomposition D_q. Let G_f be the open translation stabilizer of f. Any realizing subgroup H must be contained in G_f. Let A=D_q∩G_f. If A=1, the smallest possible field is simply K^(G_f), as in the completely split case. If A≠1 let a be a generator of its order-p socle, and put
```
       h = max{ n≥0 : a ∈ p^n G_f }.
```
Then the minimum possible field degree over Q is exactly
```
                   [G:G_f] · p^(h+1).
```
Indeed for cyclic A, requiring H∩A=1 is equivalent to seeing a nontrivially in the quotient G_f/H. Since a∈p^hG_f, such a quotient has exponent at least p^(h+1). Conversely the class of a in G_f/p^(h+1)G_f is nonzero by definition. This is a profinite abelian group, so some finite quotient of it still sees a. Decompose that finite abelian p-group into cyclic factors and project onto one that sees a. Its exponent is at most p^(h+1), and the same lower bound forces it to be exactly p^(h+1). Taking its kernel gives the desired field. The height is finite for nonzero a because a survives some finite p-group quotient of G_f.

In particular the local degree can be just p while the first finite global obstruction field has **arbitrarily large** degree p^(h+1). To realize this, take a cyclic degree-p^(h+1) auxiliary field in which a chosen tame prime q≡1 mod p is unramified of exact Frobenius order p. This is the standard [auxiliary cyclotomic local-degree construction](https://github.com/eliottcassidy2000/math/blob/9cd8d5c1bfb2a9df2b186a6abc7ec399e3ca16a3/05-knowledge/results/fermat_actual_habiro_exponent_drop_infinite_local_degree_20261210.md). Make all later auxiliary fields split q, choose distinct conductors, and make every other prime deep if desired. Distinct conductors give the product Galois group, and D_q is the top order-p subgroup of the first cyclic factor, of height h. The nonzero constant untwisted profile at q has G_f=G, so its claimed degree follows. For p=3, q=7, the first choices of prime conductor below 500,000 for h=0,1,2,3,4 are 13, 19, 5347, 26731, 119557; their degree-3^(h+1) quotients all have local degree exactly three at 7.

These are precise descent and non-descent statements for arithmetic cohomology classes. They do not compute the analytic realization or assert that a smallest global class field is the same object as a smallest marking.

```js
const replay=function replay(){
 const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
 const pow=(a,n,p)=>{let z=1;while(n){if(n&1)z=z*a%p;a=a*a%p;n>>=1;}return z;};
 const data=[];
 for(let h=0;h<=4;h++){
  const d=3**(h+1);let found;
  for(let l=d+1;l<500000;l+=d)if(l!==7&&prime(l)){
   const x=pow(7,(l-1)/d,l);if(x!==1&&pow(x,3,l)===1){found=l;break;}
  }
  if(!found)throw Error(h);data.push(found);
 }
 return data;
};
if(String(replay())!=="13,19,5347,26731,119557")throw Error("local order replay");
```
