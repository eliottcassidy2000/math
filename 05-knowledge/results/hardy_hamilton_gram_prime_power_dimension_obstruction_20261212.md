# A prime-power obstruction to Hamilton Gram-rank loss

The [grid-root criterion](https://github.com/eliottcassidy2000/math/commit/767413bd6c4e92084973f4bce4211d0d3920c4d4) says that a source–sink bias can cost the universal Hamilton moment Gram matrix one rank only if its null polynomial has all roots on the signed-sum grid. Its root sum would then be a positive integer S with

    S² = r² D_r / D_(r−1),       D_j = Σ_(i≤j) binom(n−1,i).

**If n=p^k+1 for any prime p≥5, the loss is impossible for every 1≤r<n.** This is uniform in the product order, rather than a finite scan or a hypothesis growing as n≥4r². In particular it applies to n=6,18,258,65538 from the four Fermat primes beyond 3. This is only a dimension obstruction, not the construction of an optimum bank.

For r≥n/2 and r<n use the full-moment endpoint bound in the cited criterion. At first order its square criterion cannot hold: if the even n=m² were square, (m−1)(m+1)=p^k has coprime positive factors, so m−1=1 and p^k=3. It remains to consider 2≤r≤n/2, allowing the overlap.

Write P=p^k=n−1, r=p^t u, p∤u. All nontrivial intermediate binomial coefficients of P vanish mod p, so D_(r−1)≡1. The identity

    binom(P,r) = (P/r) binom(P−1,r−1)

and (1+X)^(P−1)≡(1+X^P)/(1+X) mod p give valuation k−t and unit residue (-1)^(r−1)/u for the binomial coefficient. Thus the root sum equation would give

    v_p(S²−r²)=k+t,
    (S²−r²)/p^(k+t) ≡ u (-1)^(r−1) mod p.

Because t<k, S has valuation t as well. Divide S and r by p^t. For odd p, at most one of the resulting sum and difference is divisible by p, so the valuation equality forces S≡±r mod P.

The range r<S<P leaves only S=P−r. Indeed S²>r² and D_(r−1)≥binom(P,r−1) gives S²≤nr≤n²/2<P² for n≥4. But S=P−r makes the displayed unit congruent to −2u, forcing −2≡(-1)^(r−1) mod p. This is impossible at p≥5. At p=3 the same local argument excludes every even r in the intermediate range, but the odd-r residue coincidence means this proof is not a classification there.

## Exact replay of the valuation and reflection obstruction

```js
const val=(z,p)=>{let t=0;while(z%p===0n){z/=p;t++}return t};
let tested=0;
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53]){
 for(let P=p,k=1;P<=1500;P*=p,k++){
  const prime=BigInt(p),N=BigInt(P);let C=1n,D=1n;
  for(let r=1;2*r<=P+1;r++){
   const R=BigInt(r);C=C*(N-R+1n)/R;
   if(r>=2){
    const e=val(R,prime),R0=R/prime**BigInt(e),U=C/prime**BigInt(k-e);
    if(val(C,prime)!==k-e||(U*R0-(r%2?1n:-1n))%prime!==0n||D%prime!==1n)throw Error([p,k,r]);
    const num=R*R*(D+C),opt=N-R;
    if(num>=N*N*D||num<=R*R*D)throw Error("range");
    if((p>=5||r%2===0)&&num===opt*opt*D)throw Error("obstruction");
    tested++;
   }
   D+=C;
  }
 }
}
console.log(tested);

```
