# Exact prime density of cubic Schur packing, and an odd-index independence law

Write i(p)=(p−1)/ord_p(2) for the index of doubling modulo p. For every fixed positive odd k, the natural density, relative to all primes, of

    ord_p(2) odd and k | i(p)

is **7/(24 k φ(k))**, unconditionally. In particular, the prime strata that admit a perfect Schur packing among their odd doubling orbits have density **7/144**, by the [unit-orbit cubic criterion](https://github.com/eliottcassidy2000/math/commit/98c3245b2ce8bc7c8fc9fdead6e768f3c83a3e72) (see the independent [Jacobi-sum proof](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf)). The original literal cube-root packet criterion, which requires p≡1 mod 3 and 3∤ord_p(2) in addition to odd order, has full density **7/192**. Its narrower p≡7 mod 8 subfamily has density **1/32** as in the [earlier packet note](https://github.com/eliottcassidy2000/math/commit/3da4ea61f3bbbca02a4cd97811fa1b1b9fa2d7b7). The flexibility of the cubic character thus adds density **7/576**, not just the exceptional example 919.

## Two splitting fields with no common register

Use the Chebotarev splitting translation familiar from [Moree's order-divisibility paper](https://arxiv.org/abs/math/0407421). Up to ramified primes, k|i(p) is complete splitting in E_k=Q(ζ_k,2^(1/k)): over F_p, it asks for the k roots of unity and one k-th root of 2. The extension has degree kφ(k): 2 is unramified in Q(ζ_k) for odd k, so X^k−2 is Eisenstein at a prime above 2. For k=1 read E_1=Q.

For j=v_2(p−1)≥1, odd order is equivalent to complete splitting in A_j=Q(ζ_(2^j),2^(1/2^j)) but not in B_j=A_j(ζ_(2^(j+1))). The latter difference selects precisely v_2(p−1)=j. Both fields are Galois 2-extensions unramified away from 2, by the power-of-two cyclotomic and binomial discriminants. If one intersects E_k in a field I, Gal(I/Q) is a 2-group and the odd-order group Gal(E_k/Q(ζ_k)) maps trivially into it. Thus I lies in Q(ζ_k), which is unramified at 2. The intersection is unramified at all finite primes and hence equals Q by the discriminant bound of Minkowski. Chebotarev on the composita therefore multiplies each fixed-j density by 1/(kφ(k)). This is independence of the split conditions, not independence of prime events asserted without a field intersection calculation.

## Summing the dyadic shells

The shell densities without the odd index restriction are 1/[A_j:Q]−1/[B_j:Q]. At j=1 the degrees are 2 and 4. At j=2 they are both 8. At j≥3 the degrees are 2^(2j−2) and 2^(2j−1): each cyclotomic base contains √2 but not the positive fourth root of 2. Indeed any subfield of an abelian Galois extension is Galois, while Q(2^(1/4)) is not. Over the cyclotomic base the group of the radical extension acts on 2^(1/2^j) by roots of unity; its degree is exactly 2^(j−1), since √2 is already fixed and a smaller degree would fix 2^(1/4). For j=2 on Q(i), the same argument with √2 absent gives radical degree 4; on Q(ζ_8) the radical degree is 2. Consequently the sum is 1/4+Σ_(j≥3) 2/4^j=7/24, the classical value. Truncation is legitimate for natural density: the omitted primes are in p≡1 mod 2^J, of density 1/φ(2^J), tending to zero. Multiplication by the odd splitting factor now gives the claimed law.

## How much the cubic character adds

For the literal cube-root packet, at exact b=v_3(p−1)≥1 require 3^b|i(p). This is splitting in E_(3^b) minus splitting in E_(3^b)(ζ_(3^(b+1))). The degrees are 3^bφ(3^b) and 3^bφ(3^(b+1)), again by Eisenstein at 2; their reciprocal difference is 1/9^b. The same intersection argument applies to either field: any 2-group quotient kills the odd radical kernel, and the cyclotomic base has odd conductor. Multiply each shell by the dyadic factor 7/24 and sum b (the p≡1 mod 3^B tail vanishes). This gives (7/24)/8=7/192. Keeping only j=1 gives (1/4)/8=1/32; odd order with j=1 is exactly p≡7 mod 8. Subtraction from 7/144 gives 7/576.

## Replay (not used to infer density)

For the 78,498 primes at most 10^6, k=1,3,5,9,15 gives counts 22,947; 3,819; 1,143; 430; 198 respectively. The full literal cube-root count is 2,849.
```js
function pow(a,k,p){let r=1;for(;k;k>>=1,a=a*a%p)if(k&1)r=r*a%p;return r}
function census(N,K){
 const mark=new Uint8Array(N+1);const counts=K.map(()=>0),literal=K.map(()=>0);
 let primes=0;
 for(let p=2;p<=N;p++)if(!mark[p]){
  primes++;if(p*p<=N)for(let j=p*p;j<=N;j+=p)mark[j]=1;
  if(p===2)continue;let u=p-1;while(u%2===0)u/=2;
  if(pow(2,u,p)!==1)continue;
  for(let i=0;i<K.length;i++){const k=K[i];if((p-1)%k===0&&pow(2,(p-1)/k,p)===1)counts[i]++;}
  if(p%3===1){let w=u;while(w%3===0)w/=3;if(pow(2,w,p)===1)literal[0]++;}
 }
 return {primes,counts,literal:literal[0]};
}
const got=census(1_000_000,[1,3,5,9,15]);
if(JSON.stringify(got)!==JSON.stringify({primes:78498,counts:[22947,3819,1143,430,198],literal:2849}))throw Error(JSON.stringify(got));
```

The density is about prime terminal strata of the finite route dictionary. It predicts neither the existence of further Fermat primes nor an absolute shtuka.
