# Erdős #44: a Chebotarev sieve for the four-mark seed 0,1,3,8

**PROVED, restricted.** The primes \(p\) for which one undilated Bose–Chowla chart can contain \(\{0,1,3,8\}\) have upper relative density at most **\(27/385\)** among primes. The finite order filter giving this bound has exactly that density; it is not a density of successful charts. The analogous prime Singer filter below gives \(10/63\). This builds on the previously identified cubic norm and the Bose/Singer splitting dichotomy, not an unrestricted result for [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## Algebraic setup

Exclude finitely many ramified primes throughout. In the Bose test, the powers through exponents 1 and 3 put \(u+u^p=-1\) for a base \(u\notin\mathbb F_p\); exponent 8 then requires
\[
 f(r)=r^3-4r^2+3r-1=0,\qquad r=u^{p+1}.
\]
For example \(P_8(z)-P_8(-1-z)= (2z+1)(w^3+4w^2+3w+1)\) with \(P_8(z)=1+\cdots+z^7\) and \(w=z(z+1)\). Let \(K\) split \(f\), with roots \(r_1,r_2,r_3\). The cubic is irreducible by the rational root test, and has discriminant \(-31\), so \(\operatorname{Gal}(K/\mathbb Q)=S_3\). In \(\mathbb Q(r_i)\),
\[
  1-4r_i=(r_i-1)^4(-3r_i^2+8r_i+4).
\]
The last factor is the discriminant of the other two roots. The roots \(u_i,v_i\) of \(z^2+z+r_i\) therefore lie in \(K\). When Frobenius fixes \(r_i\), these roots exchange exactly when it exchanges the other two cubic roots. Thus a Bose candidate is possible only in the transposition class; then its only two non-base-field candidate values are conjugate. Write \(z_i=v_i/u_i\) with either orientation; inversion will not change a power test.

There are two separate cyclic order tests: \(r_i\) must generate \(\mathbb F_p^\times\) and \(z_i\) the norm-one group of order \(p+1\). Together they are equivalent to a primitive \(u_i\), by writing \(u_i\) as a power of any primitive element and using \(\operatorname{lcm}(p-1,p+1)\) at the level of missing prime factors. A square test on \(r_i\) accounts for the common prime 2 in both orders. A key extra constraint is exact:
\[
  r_i=\left(\frac{r_i}{r_i-1}\right)^3
\]
because \((r_i-1)^3=r_i^2\). As a result \(p\equiv1\bmod3\) is impossible; at \(p\equiv-1\bmod3\) test \(z_i\) for being a noncube in the norm-one group.

## Independent finite power exclusions

Put \(B=K(\zeta_{1155})\), where \(1155=3\cdot5\cdot7\cdot11\). The cyclotomic Galois group and \(S_3\) are independent: their intersection is at most the unique quadratic abelian subfield \(\mathbb Q(\sqrt{-31})\) of \(K\), ramified at 31 and hence not in the cyclotomic factor. Over \(B\), adjoin square roots of all \(r_i\), cube roots of all \(z_i\), and \(\ell\)-th roots of both families for \(\ell=5,7,11\). Each is Galois over \(B\) of prime-power degree for its own prime, and their compositum is normal over \(\mathbb Q\) because permutations merely relabel the roots and possibly invert the \(z_i\). The distinct prime-power extensions are linearly disjoint over \(B\), by successively comparing coprime degrees. Hence conditional on a Frobenius element in \(B\), lifts in these separate prime-power groups are uniformly and independently distributed in the group count.

The replay certifies the following non-power facts in \(B\): each \(r_i\) is not a square, each \(z_i\) is not a cube, and each \(r_i,z_i\) is not an \(\ell\)-th power for \(\ell=5,7,11\). In each test a prime splitting completely in \(B\) reduces one appropriate conjugate to a value whose \((p-1)/\ell\) power is not 1. Such a reduction tests the characteristic-zero claim: an algebraic root of a unit remains an integral unit at the place. The witnesses are \(p=4621,18481\), both 1 modulo 1155, at which the cubic splits completely. Conjugacy and inversion give the claims for all indices and either orientation. No assertion about Kummer rank within a prime is needed to count the Bose filters.

Condition on a transposition with fixed root \(r_i\). If \(p=1\bmod\ell\) and we test \(r_i\), write the action on its radical as \(w\mapsto\zeta_\ell^c w\). All \(c\bmod\ell\) occur equally under the lifts, because adjoining this radical has degree \(\ell\) over \(B\). The power test fails to advance the order exactly when \(c=0\). For \(p=-1\bmod\ell\) and odd \(\ell\), test \(z_i\): Frobenius inverts it and sends \(w\mapsto\zeta_\ell^c/w\), so its square sends \(w\mapsto\zeta_\ell^{-2c}w\). Thus \(z_i\) is an \(\ell\)-th power in the norm-one group exactly when \(c=0\). Indeed it is an \(\ell\)-th power in \(\mathbb F_{p^2}^\times\) exactly in that case, and \(\ell\nmid p-1\) makes this equivalent to the norm-one group condition. Reduction modulo the finite set of ramified primes is explicitly excluded in this group argument.

Now average using [Chebotarev's density theorem](https://gdz.sub.uni-goettingen.de/id/PPN235181684_0095?tify=%7B%22pages%22%3A%5B195%5D%2C%22view%22%3A%22info%22%7D). The transposition factor is \(1/2\), the nonsquare factor \(1/2\), the \(p=-1\bmod3\) factor \(1/2\), and the noncube there has factor \(2/3\). Each of the remaining \(\ell\)'s acts only in the two classes \(p=\pm1\bmod\ell\), with failure probability \(1/\ell\) in either. The CRT on the base cyclotomic group and the prime-power disjointness above yield the finite filter density
\[
  \frac1{12}\prod_{\ell=5,7,11}
       \left(1-\frac{2}{\ell(\ell-1)}\right)
   =\frac{27}{385}.
\]
This is exact for passing those local tests only. Larger prime divisors of \(p\pm1\) are not controlled.

## Prime Singer side

For comparison let the Singer generator representative satisfy \(u^3=a u+b\) from the 3-mark. The 8-mark forces \(a^3+b^2=0\). Here \(b\ne0\), so \(a\ne0\); scale by \(-b/a\) to obtain \(v^3+v-1=0\). The roots of this cubic are \(v_i=(r_i-1)/r_i\), with \(r_i=v_i^{-3}\). Thus \(K\) is again the splitting field, and this time Frobenius must be a 3-cycle. The candidate has norm one. At \(p\equiv1\bmod3\) its projective order divides \((p^2+p+1)/3\), so that class is impossible.

At \(\ell=7\), the test matters exactly when \(p\) has order 3 modulo 7, a third of the nonzero classes. Adjoin seventh roots of the \(v_i\) over \(B\). Their classes have Kummer rank two: their product is 1, each is nontrivial by the \(r_i\) test above, and a one-dimensional span would be fixed by all transpositions (each transposition fixes one nonzero class) and hence make all classes equal. The product relation would then force them to be trivial since \(7\ne3\). Consequently the lifts are parametrized by the triples of exponents summing to zero mod 7. For a 3-cycle, varying the lift varies the cube of Frobenius on a seventh root by the linear functional with coefficients \(1,p,p^2\) in cyclic order, up to a permutation depending on orientation. This functional is nonzero on the sum-zero subspace for an element \(p\) of order 3. Thus precisely one seventh of the lifts give a seventh power in \(\mathbb F_{p^3}\); since \(7\nmid p-1\), this is equivalent to a seventh power in the projective group. The finite Singer filter has relative density \((1/3)(1/2)(1-1/21)=10/63\). Neither calculation proves infinitely many charts in its surviving set.

## Exact witness replay

```js
const rows=[["r2",4621,[1556,3521,4169],1556,[1929,2691],1556,4620],["r5",4621,[1556,3521,4169],1556,[1929,2691],1556,1153],["eta5",4621,[1556,3521,4169],1556,[1929,2691],3612,4393],["r7",4621,[1556,3521,4169],1556,[1929,2691],1556,3389],["r11",4621,[1556,3521,4169],1556,[1929,2691],1556,178],["eta11",4621,[1556,3521,4169],1556,[1929,2691],3612,2132],["eta7",4621,[1556,3521,4169],3521,[860,3760],1008,2418],["eta3",18481,[2790,3573,12122],2790,[8452,10028],9879,4292]];
const mod=(x,p)=>(x%p+p)%p;
const pow=(a,n,p)=>{let r=1;for(;n;n=Math.floor(n/2),a=mod(a*a,p))if(n%2)r=mod(r*a,p);return r;};
const f=(x,p)=>mod(mod((x-4)*x+3,p)*x-1,p);
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
for(const [tag,p,R,r,U,value,z] of rows){
 const ell=Number(tag.match(/[0-9]+/)[0]);
 if(!prime(p)||p%1155!==1||new Set(R).size!==3||R.some(x=>f(x,p)!==0)||!R.includes(r))throw Error("split prime");
 if(U[0]===U[1]||U.some(u=>mod(u*u+u+r,p)!==0))throw Error("quad roots");
 const v=tag.startsWith("eta")?mod(U[0]*pow(U[1],p-2,p),p):r;
 if(v!==value||pow(v,(p-1)/ell,p)!==z||z===1)throw Error("power witness");
}
let e=12,g=1;
for(const l of [5,7,11]){e*=l*(l-1);g*=l*(l-1)-2;}
if(g*385!==27*e)throw Error("density");
console.log({witnesses:rows.length,density:"27/385"});
```

Output: `witnesses=8`, Bose local-filter density `27/385`.
