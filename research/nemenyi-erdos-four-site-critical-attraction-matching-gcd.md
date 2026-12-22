# Four-site square-powerful attraction: paired-product gcd and exact local tree

This extends the [three-site critical attraction law](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md) to four sites. We prove an exact local formula and the two-sided maximal-order bracket

    log X + (4 sqrt(2)+o(1)) sqrt(log X)/log log X
       <= log max A_4
       <= log X + (sqrt(44)+o(1)) sqrt(log X)/log log X.

The leading exponent is sharp. The correction constant is not yet sharp; the missing step is a physical four-offset realization of the preferred prime inventory.

For 0<a<b<c<=X let w_p(j)=1 for j=0,1 and p^(j/2) otherwise, M_p=1+1/p+1/p^(3/2)-1/p², J_p=E product_{d=0,a,b,c} w_p(v_p(x+d)), and A_4=product_p J_p/M_p^4. This is the limiting Haar/CRT moment, not a uniform moving-offset transfer and not a pointwise #367 bound.

## 1. The hidden triangle among the six edges

Form the three matched edge products of K4:

    U=a(c-b), V=b(c-a), W=c(b-a), V=U+W.
    G=gcd(U,V,W).

At each prime let h be the minimum of all six difference valuations, k the maximum over triples of their minimum difference valuation, t=k-h, and s=sum of all six valuations -6h-3t. Then

    v_p(G)=2h+t=h+k,
    v_p(UVW/G³)=s.

Indeed if t>0 the four vertices split into a triple and a singleton at h, and all three matchings buy one internal triple edge and one external edge. At least two internal edges have depth k, so the minimum matching product valuation is h+k. If t=0 the partition is into groups of size at most two, and the deeper pairs lie in a single matching when there are two such pairs. At least two matchings then have valuation 2h. This is exactly the valuation triangle on the three paired products; s is nonnegative and is the sum of the extra pair depths in the four-site tree. In particular it is not necessary to pay for the six differences independently.

## 2. Exact four-leaf moment

Write q=sqrt(p). If h>=2 then the exact identity is

    J_p=q^(h+k)[1+4/q+1/p+s(1-1/p)]-p+1-p^-2.       (1)

For t=0 the common shells j<h contribute p^(h-1)-p+1-p^-2. Above h, each of four isolated exits contributes 1/q relative to p^h and each extra pair-depth shell contributes 1-1/p, including the terminal pair split. Thus the above-h piece is p^h[1+4/q+s(1-1/p)].

For t>0, the h-level singleton and empty child balls contribute p^h(1+1/q-1/p). From h+1 through k-1 the still-joined triple contributes q^h(1-1/p) sum q^j, which equals q^(h+k)(1/q+1/p)-p^h(1+1/q), also when k=h+1. At k the triple split (with its possible pair extension) contributes q^(h+k)[1+3/q+s(1-1/p)]. Adding common shells and cancelling the h-level terms gives (1). This cancellation is why the balanced four-site and deep-three-in-four laws depend on exactly the same matched-product gcd.

If h<=1 and k>=2, the fourth site is disjoint from the triple at p², so the earlier exact formula gives

    J_p=q^k[s+1+4/q+(1-s)/p]-q-p^-2+M_p-1.           (2)

If k<2, partition the four names by their residues mod p². Only singles and pairs occur. For a singleton contribute M_p-1 to the baseline 1, and for a pair of depth d>=2 contribute J_2(d)-1, where J_2(d)=d-(d-2)/p+2/q-p^-2. This is exact because nontrivial weight supports of different groups are disjoint. In particular when no pair is deep, J_p=1+4(M_p-1) <=M_p^4 and the normalized factor is 1+O(p^-2). Absolute convergence follows for fixed offsets.

## 3. Sharp first term, rigorous second-term bracket

Define the effective height e_p=(h+k)/2 when h>=2, k/2 when h<=1 and k>=2, and zero otherwise. Let E=sum e_p log p. In all cases 6e_p<=v_p(UVW) and the leftover powers P_p=v_p(UVW)-6e_p are nonnegative integers, at least s. Since UVW<=X^6, E<=L=log X, and B=product p^P_p<=exp(6(L-E)).

The factors (1) and (2) are bounded by the corresponding formal s=0 expression times (1+s); the s=0 expressions are positive, and their leading unit-adjusted coefficients dominate the added s(1-1/p). For k<2 with a deep pair, J_p is bounded by (P_p+1)^4 using the explicit J2 formula (P_p>=2); when P_p=0, J_p/M_p^4<=1. Thus all excess pair prices are covered by tau(B)^4. For any fixed epsilon>0 this is O_epsilon(B^epsilon). Take epsilon=1/12. The common height loss absorbs the entire pair surcharge.

The normalized s=0 logarithmic correction to e_p log p is

    4/sqrt(p)+O(1/p)  if h>=2,
    3/sqrt(p)+O(1/p)  if h<=1,k=2,
    4/sqrt(p)+O(1/p)  if h<=1,k>=3.

The first follows directly from (1), since h+k>=4 and subtracting p costs only O(1/p). The second and third follow from (2), where the subtraction q costs one sqrt(p) rung only at k=2. The sum of O(1/p) over active primes is O(log L) by the height budget (split at L). Consequently

    log A_4 <= L - (L-E)/2 + sum of those leading corrections + O(log L).

Relax the options at every prime to a square package of price log p and gain 3/sqrt(p), upgraded at extra price (log p)/2 and gain 1/sqrt(p). This dominates every actual active-prime option: h>=2 costs at least 2 log p for gain 4/sqrt(p), i.e. more than the relaxed cube (1.5 log p). The relaxed prime budget is L. Using the same marginal-price proof as in the three-site result, now with doubled budget 2L in exponent units, the square cutoff is 9L/11, cubic cutoff 4L/11, yielding (sqrt(44)+o(1))sqrt(L)/log L. The price proof is a relaxation, not a claimed arithmetic realization.

For a lower bound take (a,b,c)=(g,2g,3g) with g a squared primorial through (1-o(1))L/2, then multiply by a power of 2 to make X/6<g<=X/3. Outside primes 2,3, every p|g has h=k>=2,s=0. Its correction is 4/sqrt(p), with only O(1/p) error. Bounded-prime extras cost O(1), even when the exponent of 2 is enlarged, as (1) gives J_p comparable to p^h. Other factors have a convergent nonzero product. Therefore the prime number theorem and partial summation give 4 sum_{p<=L/2}p^-1/2=(4 sqrt(2)+o(1))sqrt(L)/log L, establishing the lower bracket.

## 4. Physical realization and square-sum obstruction

The paired-product triangle is not an arbitrary triple of integers, even though V=U+W. One concrete primitive ratio is U=W=V/2, attained by

    a=u(u+v), b=2uv, c=v(u+v), 0<u<v, gcd(u,v)=1.

Then U=W=uv(u+v)(v-u). At every odd prime the four factors u,v,u+v,v-u are pairwise coprime; their divisibilities correspond exactly to the four possible triple-clusters, no common four-site scale. The possible 2-adic overlap is separate. This is a literal four-way prime placement chart, but arbitrary large square or cube primorial blocks need to satisfy both additive relations.

A special obstruction is already classical: u, v, u+v and v-u cannot all be positive squares. With A²=v+u, B²=v-u and C²=v, the triangle with legs A+B,A-B and hypotenuse 2C would have square area u, contradicting Fermat's right-triangle theorem. This does NOT exclude squareful factors, mixed cubic rungs or other rational ratios. It explains why procurement of the four terminal triple-clusters is the decisive unresolved question rather than just another separable knapsack. For near equality in the upper bound, the physical matched triangle must retain essentially all of its height, and the relaxed inventory loses gain on every common four-site prime charged more than a cube.

## Three independent historical routes

* [Triangle-degree and book dictionary for #1033/#600](https://github.com/eliottcassidy2000/math/commit/203fbbe921ef5aae0e3ec9688469e90e455a1518): count overlap on actual marked edges and retain the K4 correction. Here K4's three perfect matchings, rather than independent edge counts, expose the triangle U+W=V and the exact residual s.
* [Close-block CRT isogeny distance and hidden shortest lengths](https://github.com/eliottcassidy2000/math/commit/fea29c621eb9ad6b58446446f1d2ee569b694d93): paired local signs can survive while integral block heights differ sharply; the harmonic chart above similarly requires physical nearby factors u,v after local prime allocations, not just local congruence compatibility.
* [Two 64-cubes and Catalan's 4/27 discriminant slice](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md): the marked chart preserves named coordinates but not all quotient symmetries. Here the K4 matching projection preserves the complete common/triple scale but forgets which site was left outside; the u,v mark supplies one actual realization of that extra structure.

## Exact local replay

All 7,700 literal panels (primes 2,3,5,7,11; 0<a<b<c<=22) pass using integer pairs in Q(sqrt(p)): 7,446 low, 244 low-trunk triples, 6 common pair/split, 4 common-trunk triples. An additional floating point scan of the same five primes through 40 gives 49,400 panels. The proof and formula are all-depth. The following JavaScript function body checks the exact panels; J is scaled by p² and the unique deepest leaf expectation is summed as a geometric tail.

```js

const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],scl=(a,n)=>a.map(x=>x*n),mul=(a,b,p)=>[a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],qp=(j,p)=>j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n];
let count=0,types={};
for(let P of [2,3,5,7,11]){
 let p=BigInt(P),v=n=>{let k=0;while(n%P===0){n/=P;k++;}return k;};
 for(let a=1;a<=22;a++)for(let b=a+1;b<=22;b++)for(let c=b+1;c<=22;c++){
 let u=[0,a,b,c],vals=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)vals.push(v(u[j]-u[i]));
 let h=Math.min(...vals),K=Math.max(...vals),k=h;
 for(let i=0;i<4;i++){let z=u.filter((_,j)=>i!==j);k=Math.max(k,Math.min(v(z[1]-z[0]),v(z[2]-z[0]),v(z[2]-z[1])))}
 let t=k-h,s=BigInt(vals.reduce((a,b)=>a+b,0)-6*h-3*t),J;
 if(h>=2)J=add(mul(qp(h+k,p),[(1n+s)*p*p+(1n-s)*p,4n*p],p),[-(p**3n)+p*p-1n,0n]);
 else if(k>=2)J=add(mul(qp(k,p),[(1n+s)*p*p+(1n-s)*p,4n*p],p),[p-2n,1n-p*p]);
 else {
  let groups=new Map();for(let x of u){let r=x%(P*P);if(!groups.has(r))groups.set(r,[]);groups.get(r).push(x)}
  J=[p*p,0n];for(let z of groups.values()){if(z.length===1)J=add(J,[p-1n,1n]);else if(z.length===2){let m=BigInt(v(z[1]-z[0]));J=add(J,[(m-1n)*p*p-(m-2n)*p-1n,2n*p]);}else throw Error("group")}
 }
 let m=P**(K+1),S=[0n,0n];
 for(let x=0;x<m;x++){let F=[1n,0n],deep=false;
  for(let y of u){let z=x+y,j=z%m===0?K+1:v(z);let W;if(j===K+1){deep=true;W=K===0?[2n*p-1n,1n]:add(qp(j,p),qp(j-1,p));}else W=j<2?[1n,0n]:qp(j,p);F=mul(F,W,p);}
  if(K===0&&!deep)F=scl(F,p);S=add(S,F);
 }
 let den=BigInt(m)*(K===0?p:1n);if(scl(S,p*p).join()!==scl(J,den).join())throw Error([P,u,h,k,String(s),J,S].join(";"));
 count++;let ty=h>=2?(t?"triple":"pairs"):k>=2?"outer triple":"low";types[ty]=(types[ty]??0)+1;
 }
}
return {count,types};
```
