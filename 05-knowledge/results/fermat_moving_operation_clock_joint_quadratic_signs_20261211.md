# Two prescribed quadratic signs on moving maximal operation clocks

**Proved** all-prime classification of the signs of x and x²+1 at maximum order, in the odd-half-order sector. When half-order is even, the second sign is forced by an exact identity (the first is the subject of Euler's earlier classification). The input moves with the prime; there is no fixed-input Artin conclusion.

Use the [Gauss torus chart](gauss_moving_diagonal_operation_clock_all_prime_maxima_20261211.md), [Euler's quartic coset observer](https://app.slack.com/archives/C0CR5PHT4LR/p1797018554498639), and the [independent joint primitive asymptotic of Gauss](https://github.com/eliottcassidy2000/math/commit/b3a2d0009ebe7be0d0ca71201495febad8edfdcc). We ask a weaker question than simultaneous primitivity of the rational read, but close the whole finite remainder. The key quadratic identity also appears independently in Gauss's later joint-asymptotic result.

## Statement

At an odd prime p, use nonzero x with x²+1 and 2x²+1 nonzero. Put v²=−2x²−1, epsilon=chi(−2x²−1), T=p−epsilon, h=T/2, and w=(x²+v)/(x²+1). The phase is w². Write chi for the rational quadratic character and eta_T for the torus quadratic character. On all such x,

    chi(x²+1)=epsilon * chi(−2) * eta_T(w).

In particular if h is even and w² has the maximum order h, eta_T(w)=−1, so the rational sign is forced. No uniformity claim for that sign is possible in this sector.

If h is odd, and w² must have the maximum order h, the sign pairs (chi(x),chi(x²+1)) are classified as follows.

* In the split carrier (p=3 mod 4), all four pairs occur for every p>3. At p=3 none occur.
* In the nonsplit carrier (p=1 mod 4), all four occur except:
  - p=5: only (+,−);
  - p=13: only (+,+) and (−,−);
  - p=17: all except (+,+).

In particular, simply specifying both signs can exclude more primes than specifying just chi(x), including a new obstruction at 17 without losing all witnesses on that carrier.

## The exact sign identity and the split shortcut

The inverse trace chart is R(w)=−(w²+1)/(w−1)²=x², hence 1+R(w)=−2w/(w−1)². In the split carrier its quadratic sign is plainly chi(−2) eta_T(w). In the nonsplit carrier (w−1)^(p−1)=−w^(−1) by w^p=w^(-1). Raising the expression to (p−1)/2 gives −chi(−2) w^((p+1)/2). This proves the identity in both carriers at once.

If h is even and the phase has order h, w has order 2h (squaring an element of even order h would give h/2), so its sign is −1. If h is odd the signs place w in the order-h subgroup or its negative coset. Negating w preserves w² but interchanges these two cosets. One computes R(−w)=R(w)/(−1−2R(w)), so chi(R(−w))=epsilon chi(R(w)). Thus at odd h in the split carrier, any Gauss witness also gives a witness with opposite rational sign, from −w. Independently ±x give opposite input signs because p=3 mod 4. The order-one case p=3 is directly empty.

## Nonsplit character estimate per head coset

Here p=1 mod 4 and h is odd, so fix one of the two cosets w in sigma H_h (sigma=±1), which fixes the rational sign. For each divisor e of h, the exact-order sieve uses the coset sigma H_(h/e), with coefficient mu(e). It is the image of w=sigma z^d on the whole torus, d=2e, with d preimages each. For a target input sign, prescribe one of the two square cosets of fourth powers for R(w): chi_4(x²)=chi(x), so this distinguishes both signs without choosing a root.

The compactified torus is a genus-zero curve with a rational point. The Kummer curve y^4=c R(sigma z^d), twisted to the requested square coset, is geometrically irreducible by its simple zeros. Over the algebraic closure it has 2d simple zeros and d double poles, at which the ramification losses for the degree-four map are respectively 3 and 2. Hence its genus is 4d−3 by Riemann–Hurwitz. By [Hasse–Weil](https://www.ams.org/bull/1949-55-05/S0002-9904-1949-09219-4/S0002-9904-1949-09219-4.pdf), its point count differs from p+1 by at most (8d−6)sqrt(p). Removing the fiber over each zero costs at most one rational point and each pole at most two; the two geometric torus boundary points cost at most eight in total. As the remaining points count 4d preimages per coset success, the number of qualifying w in this coset differs from |H_(h/e)|/4 by at most

    [(8d−6)sqrt(p)+4d+10]/(4d) <= 2sqrt(p)+1.

Here the additional two allow |T−(p+1)|<=2; in the nonsplit case it is zero. Möbius summation gives main term phi(h)/4 and error at most 2^omega(h)(2sqrt(p)+1) in each of the four sign bins. A valid w corresponds to two x and vice versa (the inverse pair for each x), so this also counts inputs of the prescribed signs. For h>1 the excluded central w=±1 never occur.

## Finite remainder, not a cutoff extrapolation

For h>=100 and p=2h−1 we have 16(2sqrt(p)+1)^2/h <140. Thus a missing bin must have

    F(h)=phi(h)^2/(4^omega(h) h) <= 140.

The function F is multiplicative with F(q^a)=q^(a−1)(q−1)^2/(4q). For odd primes the only factors below one are the first powers of 3 and 5, with joint minimum 4/15. Therefore each prime q>=7 in the remainder satisfies (q−1)^2<=2100q. Below that bound, enumerating the 3- and 5-parts and then the increasing factors for q>=7 gives every candidate h, with all odd h<100 added. The replay uses exact rational comparisons (BigInt), checks every candidate's primality and actual torus powers for each requested sign, and finds 10,656 candidate h (maximum 17,612,595), 3,183 prime jobs, and exactly the three nonsplit exception rows stated above. The largest least successful positive witness is 170. Input reversal is valid here since p=1 mod 4 preserves both signs. Testing (w²)^(h/q) !=1 for all primes q|h suffices because w² already has order dividing h.

```js
function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let k=3;k*k<=p;k+=2)if(p%k===0)return false;return true;}
const small=[3,5],large=Array.from({length:2100},(_,k)=>k+7).filter(p=>prime(p)&&(p-1)**2<=2100*p),H=new Set();
for(let h=1;h<100;h+=2)H.add(h);
function G(v,A,B,start){
 H.add(v);
 for(let i=start;i<large.length;i++){
  const p=large[i],b=B*BigInt(4*p);let a=A*BigInt((p-1)**2),u=v*p;
  for(;a<=140n*b;a*=BigInt(p),u*=p)G(u,a,b,i+1);
 }
}
function F(i,v,A,B){
 if(i===small.length){if(A<=140n*B)G(v,A,B,0);return;}
 F(i+1,v,A,B);
 const p=small[i],b=B*BigInt(4*p);let a=A*BigInt((p-1)**2),u=v*p;
 for(;a<=525n*b;a*=BigInt(p),u*=p)F(i+1,u,a,b);
}
F(0,1,1n,1n);
function pf(n){let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;}
function solve(p,h){
 const factors=pf(h),P=BigInt(p),mod=x=>(x%P+P)%P;
 function sp(z,k){let a=1n;for(;k;k=Math.floor(k/2),z=z*z%P)if(k%2)a=a*z%P;return a;}
 const leg=z=>sp(mod(z),(p-1)/2)===1n?1:-1;
 const have=new Map(),targets=["1,1","1,-1","-1,1","-1,-1"];
 for(let x=1;x<=(p-1)/2&&have.size<4;x++){
   let u=BigInt(x),a=u*u%P,m=(a+1n)%P,D=mod(-2n*a-1n);
   if(!m||!D||leg(D)!==-1)continue;
   const key=[leg(u),leg(m)].join(",");if(have.has(key))continue;
   let inv=sp(m,p-2);
   function mul([a,b],[c,d]){return [(a*c+D*b*d)%P,(a*d+b*c)%P];}
   function pow(z,k){let a=[1n,0n];for(;k;k=Math.floor(k/2),z=mul(z,z))if(k%2)a=mul(a,z);return a;}
   let w=[a*inv%P,inv],z=mul(w,w);
   if(factors.every(q=>{let [v,b]=pow(z,h/q);return v!==1n||b!==0n;}))have.set(key,x);
 }
 return [targets.filter(k=>!have.has(k)),Math.max(0,...have.values())];
}
let work=0,largest=0,miss=[];
for(const h of H){let p=2*h-1;if(!prime(p))continue;work++;let [k,v]=solve(p,h);largest=Math.max(largest,v);if(k.length)miss.push([p,k]);}
console.log({candidates:H.size,maxH:Math.max(...H),work,largest,miss:miss.sort((a,b)=>a[0]-b[0])});
```
