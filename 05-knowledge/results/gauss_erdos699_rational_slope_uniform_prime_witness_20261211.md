# Rational-slope strips for the common binomial prime problem

Consider [Erdős #699](https://conjectures.io/problems/erdos699-erdos-699) with 1≤i<j≤n/2. The [central-band proof](https://github.com/eliottcassidy2000/math/commit/466fdcf1a93f6458b01ff5ec134cbd6886cf574b) handles n−2j≤i. A different route gives unconditional, uniform strips around **every rational slope**. The shared prime comes from the first base digit in both binomial coefficients. It uses only the first three or four numerator terms; two eligible terms are enough.

Write

    qj = hn−u,    0<h<q,    gcd(h,q)=1,
    Y(n) = (log_2 n)(log_3 n)/(log_4 n),

where log_k means k-fold iterated natural log (as usual with small arguments clamped). There is an effective absolute c>0 such that for all sufficiently large n, every admissible triple satisfying

    max(i, 2q+|u|) ≤ c Y(n),

with i≥3 when q≥3 and i≥4 when q=2, has a common prime **strictly larger than** max(i,2q+|u|). The thresholds and the conclusion are uniform in h,q,i,u within this range. In particular this covers j=floor(hn/q) at every fixed rational slope 0<h/q≤1/2 and every sufficiently large n, with i allowed to grow on the displayed scale. For q≥3 these strips can lie far outside the central band. The unrestricted conjecture is not proved.

## Exact quotient-phase test

Choose a row offset 0≤a<i with ha≠u modulo q, and take p | (n−a) prime with

    p > max(i,q,(q−h)a+u,ha−u).

Then p divides binom(n,i) and the first digit is n mod p=a. Put v=ha−u. The hypotheses give |v|<p and p+v>qa. Because p and q are coprime, there is a unique ℓ∈{0,...,q−1} with v+ℓp divisible by q. It is not zero by the choice of a. Therefore

    j mod p = (v+ℓp)/q > a,

since this quotient is an integer in (0,p). This gives a carry in the other binomial too. It is a single common witness, not a lower bound for two separate sets of primes. In contrast to the halfway parity test, the quotient now has q−1 usable phases, and just one forbidden offset class h⁻¹u mod q.

If q≥3, among {0,1,2} at most one offset is forbidden. If q=2, among {0,1,2,3} exactly two are forbidden. All those offsets occur in the first numerator block under the stated conditions. At two distinct eligible offsets the thresholds in the display above are bounded by max(i,2q+|u|): for q≥3 use a≤2 and h,q−h≤q−1; at q=2 use h=1 and a≤3. The gap between the two numerator terms is at most three.

## Uniform supply of a prime on one of the two short rails

By [Stewart's effective smooth-number gap theorem](https://arxiv.org/abs/2308.02444), for sufficiently small absolute c>0, two distinct integers between n−3 and n cannot both have all prime factors at most cY(n), once n is effectively large. Here is the uniformity detail. Apply his Theorem 1 with monotone cutoff y(x)=2cY(x) at large x. Its exponent is δ(C y(x)) with δ(t)=exp(t log_2(t)/log(t)) and effective C. For this choice log δ(Cy(x))=(2Cc+o(1)) log_2 x. Choose c so the exponent is bounded by (log x)^(1/2). For two candidate smooth terms between n−3 and n, the increasing smooth-filtered sequence then has a consecutive pair in that same interval; the theorem gives a gap at least x^(1−o(1)), in particular greater than three. Both candidate terms qualify for this filter because y(x)≥cY(n) throughout that bounded interval. This is a contradiction. Thus some eligible numerator term supplies p>cY(n), or more than every prescribed threshold in the strip theorem.

## Exact carry replay

The finite replay checks 1,250,376 instances of the quotient-phase lemma using Legendre's factorial valuations, over denominator q≤13. Of these, 1,180,834 lie outside n−2j≤i. It does not attempt to evaluate Stewart's large-n cutoff.

```js
function replay(){
 const max=750,pr=Array(max+1).fill(true);pr[0]=pr[1]=false;for(let j=2;j*j<=max;j++)if(pr[j])for(let k=j*j;k<=max;k+=j)pr[k]=false;
 const P=Array.from({length:max+1},()=>[]);for(let p=2;p<=max;p++)if(pr[p])for(let t=p;t<=max;t+=p)P[t].push(p);
 const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(a,m)=>(a%m+m)%m;
 const pk=(n,j,p)=>{let x=1,k=0;while((x*=p)<=n)k+=Math.floor(n/x)-Math.floor(j/x)-Math.floor((n-j)/x);return k};
 let checked=0,outside=0;const rails=new Map();
 for(let n=15;n<=max;n++)for(let q=2;q<=13;q++)for(let h=1;h<=q/2;h++)if(gcd(h,q)===1)
 for(let u=-10;u<=10;u++){
  const j=(h*n-u)/q;if(j%1||j>n/2||j<4)continue;
  for(let i=q===2?4:3;i<=Math.min(j-1,12);i++){
   const eligible=Array.from({length:Math.min(i,q===2?4:3)},(_,a)=>a).filter(a=>mod(h*a-u,q));
   if(eligible.length<2)throw Error("two terms");
   for(const a of eligible)for(const p of P[n-a]){
    if(p<=Math.max(i,q,(q-h)*a+u,h*a-u))continue;
    if(mod(n,p)!==a||mod(j,p)<=a||!pk(n,i,p)||!pk(n,j,p))throw Error([n,i,j,p,a,h,q,u]);
    checked++;if(n-2*j>i){outside++;rails.set(q,(rails.get(q)||0)+1);}
   }
  }
 }
 return {checked,outside,rails:[...rails]};
}
console.log(replay());
```
