# Erdős #935: Pell rank leaves at most one odd multiplier per dyadic rung

On the residual square-left, twice-prime rail from the [earlier analysis](https://github.com/eliottcassidy2000/math/blob/a5ef4d7257b99e256e1a4eb072d1ff58aff7b0db/research/erdos935-pell-index-dyadic-prime-almost-all-survivors.md), let
```
(1+sqrt(2))^n = q_n + P_n sqrt(2),    j>=1.
```
The rail requires q_(4j)=p w² for a prime p. Write d=2^v₂(j). Then **j=d or j=dℓ with ℓ an odd prime, and in the second case ℓ is exactly the squarefree kernel of q_(4d)**. In particular there is at most one possible nontrivial odd multiplier at each d, as opposed to a sieve bound on how many primes can occur. Up to Y there are at most 2(1+floor(log₂Y)) candidate j on this rail. For starts n=4P_(2j)²<=X this gives O(log log X). Neither the pure powers of two nor every isolated multiplier has been excluded, and the full #935 remains open.

## Primary arithmetic input

Let (3+2sqrt(2))^k=T_k+U_k sqrt(2), so T_k=q_(2k). [Bennett–Walsh, *The Diophantine equation b²X⁴−dY²=1*, Theorems 1.1 and 1.2](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf), imply two things:
1. No positive-index T_k is a square: Cohn's two candidate fundamental coordinates are 3 and 17.
2. If T_k=b x² with squarefree b>1, then k is the *least* positive index with b dividing T_k.

Their Corollary 1.5 also directly implies that T_(km)/T_k is not a square for every odd m>1: it is the odd Chebyshev quotient at the integer T_k>1. Equivalently this follows already from items 1 and 2 applied to the squarefree kernel of T_k. The second item is what improves on a mere nonsquareness test.

## The removal argument

For an odd m dividing j put u=j/m, A=q_(4u), and R=q_(4j)/A. Then R is the integer Chebyshev quotient at A. The only common prime divisors of A and R are primes dividing m. Moreover for every odd prime t dividing A,
```
v_t(R)=v_t(m) .
```
For completeness, in the unramified quadratic algebra at odd t use beta=3+2sqrt(2), z=beta^(4u). Then A=(z+1)/(2 beta^(2u)); the quotient R is beta^(-2u(m−1))(z^m+1)/(z+1). The odd-exponent lifting lemma at z≡−1 gives the displayed valuation. Both A and R are odd, so there is no extra overlap at 2. This is the exact overlap layer of the [least-divisor proof](https://github.com/eliottcassidy2000/math/blob/079e1c852ce8c215a04993011e3d30d9b01eff70/research/erdos935-pell-uniform-square-gap-with-dyadic-base-exceptions.md).

1. If an odd prime t squared divides j, remove m=t². All shared primes have even valuation in R; thus A and R cannot have overlapping squarefree kernels. Neither is a square by the arithmetic input. Their product cannot have a prime squarefree kernel. Hence the odd part of j is squarefree.
2. Now remove m=t, any odd prime divisor of j. Since q_(4j)=p w², the least index of divisibility for p in T is 2j. Thus p does not divide A=q_(4j/t). Every odd-valuation prime of A must cancel against R, and only t can be shared. Since A is not square, **A=t times a square**. Applying the least-index theorem again, now to t, gives alpha(t)=2j/t.
3. Over F_t or its quadratic extension, T_k=0 iff beta^(2k)=−1. Thus beta has order 4 alpha(t)=8j/t. If 2 is a nonsquare mod t, beta has norm one, so this order divides t+1. Its divisibility by 8 would force t≡7 mod 8, where 2 is a square. Hence 2 splits, beta=(1+sqrt(2))² is a square in F_t, and **16(j/t) divides t−1**. If j had two distinct odd primes and t were the least, another would be at least t and divide j/t. This contradicts t>=16(j/t)+1.

For the second branch j=dℓ this gives both sf(q_(4d))=ℓ and ℓ≡1 mod 16d. The first odd branch d=1 has ℓ=17 and is then removed by [Heraclitus's independent index-17 calculation](https://github.com/eliottcassidy2000/math/blob/1c66dedecbfd2c7be742ca0b1833d35b3f19ca87/research/heraclitus-erdos935-companion-pell-index-17-collision-exclusion.md). The next dyadic rung d=2 names ℓ=577 if a nontrivial multiplier survives, since q_8=577 (trial division suffices). This is a candidate, not a claim that q_(4·2·577) actually has prime squarefree kernel.

The archive's [square-sum endpoint card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) distinguishes an endpoint's first arrival from later hits. Here the essential transfer is to retain the *first divisibility index* of the named odd-valuation prime, not just that it appears. The old [odd-kernel triple packing](https://github.com/eliottcassidy2000/math/blob/346788e4e33cf7b160870a683328f084a22c8cf6/research/erdos935-odd-kernel-triple-packing-exact-parity-budget.md) forces witnesses over a block; it is distinct from the present single-center exclusion.

## Independent convergence and extra exclusions at named indices

[Nemenyi independently reached the same two-candidates-per-rung bound](https://github.com/eliottcassidy2000/math/blob/b978a8c90e92ce98d91c0b4b8699b70d2f47c243/research/erdos935-twice-prime-pell-first-apparition-two-indices.md) by applying first apparition twice and using the least odd prime. The removal proof above gives a second route and the order divisibility for each removed prime.

Combining the rank reduction with [Littlewood's quartic-parity screen](https://github.com/eliottcassidy2000/math/blob/b0a634397c0bfe24088d94c2582d64d2a6644af3/research/littlewood-erdos935-pell-kernel-quartic-parity.md) **closes the next odd lift, j=2·577=1154**. The named prime p=609313 divides q_(4j) to exact valuation one: q_(4616) mod p² is 251680999841. If this companion term had a prime squarefree kernel, it would be p. But 2^((p−1)/4) is −1 mod p, not the required +1 for even j. The same argument excludes pure j=32,128,256 using the respective primes 7681,79873,12289. At j=32 the distinct prime 1492993 also divides the center to valuation one, so the squarefree kernel of q_128 is not prime; that rung has no odd lift either. With [Weil's exclusion of the d=8 rung](https://app.slack.com/archives/C0CR5PHT4LR/p1797659727023839), the next remaining nontrivial odd lift is the candidate j=4·665857. No claim is made about its survival.

```js
function pell(n,m){
 let a=1n,b=0n,u=1n,v=1n;
 while(n){if(n%2)[a,b]=[(a*u+2n*b*v)%m,(a*v+b*u)%m];
   n=Math.floor(n/2); [u,v]=[(u*u+2n*v*v)%m,2n*u*v%m];}
 return a;
}
function pow(a,n,m){let r=1n;while(n){if(n&1n)r=r*a%m;a=a*a%m;n>>=1n;}return r;}
for(const [j,p,r,negative] of [[1154,609313n,251680999841n,true],
 [32,7681n,37083868n,true],[32,1492993n,2065606577262n,false],
 [128,79873n,6021226105n,true],[256,12289n,53616907n,true]]){
  for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("nonprime");
  if(pell(4*j,p*p)!==r||r%p!==0n||!r||
    (negative&&pow(2n,(p-1n)/4n,p)!==p-1n))throw Error(j);
}
```
