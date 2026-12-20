# The all-orbit branch Gram: genus one is the last anchor-invariant case

The [degree-four projective Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) and [split-branch hyperelliptic tilt](https://github.com/eliottcassidy2000/abstract-structures/blob/f24dd5f0720ed51e36b0c45a33f623c57d3b5b5d/abstract-concepts/hyperelliptic-paley-anchored-moment-law.md) differ in one point: when nonsplit orbits are included, the number of rational nonbranch fibers is no longer constant. Here is the exact genus boundary.

Let g≥1, d=2g+2=2h, and let D be a uniform reduced degree-d rational divisor on the projective line over an odd field of size q. Set S=#C(F_q)−(q+1), the negative of the Frobenius trace. Fix a rational point A. Conditional on A not branching, choose the twist splitting its fiber. Its exact signed mean is
```
E[S | A splits] = 1 − q^(−2g).
```
For the even statistic the twist need not be specified. Write M₀ for E[S² | A is not a branch point] and M₁ for E[S² | A is a branch point]. The gap is
```
M₀ − M₁ = 1 − g q^(−2g+2) + (g−1) q^(−2g).
```
This is zero at g=1 and positive at every g≥2. In genus two it is exactly (1−q^(−2))². Relative to the *unconditioned* all-orbit ensemble, split anchoring increases the square moment by this gap divided by q+1.

## Exact entries

Move A to infinity. For the nonbranch and branch cases use monic squarefree f of degrees d and d−1 respectively. For n≥2 write Nₙ=(q−1)q^(n−1) and Dₙ=(q−1)(qⁿ−(−1)ⁿ)/(q+1). At each finite x the diagonal sum of χ(f(x))² equals Dₙ, from the generating function (1−qu²)/[(1−qu)(1+u)]. The column's infinity coordinate is 1 in degree d and 0 in degree d−1.

At one finite site the signed sum is 1−q in degree d and 0 in degree d−1. At two distinct finite sites the signed product sum is h+1−qh in degree d and q(h−1)−h in degree d−1. To see these entries, expand the squarefree indicator as sum_{E²|f} μ(E) and exclude E meeting any read site. The remaining monic polynomial interpolates independently as soon as its degree reaches the number of sites. The only residual cases are constant at one or two sites in even degree, and linear at two sites in odd degree. For a monic linear polynomial the two-site signed sum is −1. The constant and linear residual counts are thus coefficients of (1−qu)/(1−u)^r, for r=1 or 2; the odd two-site case adds the minus sign.

Consequently
```
N_d M₀     = q D_d     + q(q−1)(h+1−qh) + 2q(1−q) + N_d
N_(d−1) M₁ = q D_(d−1) + q(q−1)(q(h−1)−h).
```
Subtract and simplify. For g≥2, writing t=q^(−2), the gap factors as (1−t)² times sum_{i=0}^{g−2}(i+1)t^i. This makes the absence of further cancellations immediate. The named-point branching probability is 1/(q+1), from N_d=q N_(d−1), giving the claimed shift from the unconditioned second moment. This is an exact local family statistic, not a global rank or height calculation.

Prime-field checks (Node; the proof works for all odd prime powers):

~~~js
function census(q,d){
 const chi=new Int8Array(q).fill(-1);chi[0]=0;for(let x=1;x<q;x++)chi[x*x%q]=1;
 const inv=Array.from({length:q},(_,x)=>Array.from({length:q},(_,j)=>j).find(j=>x*j%q===1)??0);
 const mod=x=>(x%q+q)%q, trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 function gcd(a,b){a=a.slice();b=trim(b.slice());while(b.length){const c=inv[b.at(-1)];while(a.length>=b.length){const k=a.length-b.length,l=a.at(-1)*c;for(let j=0;j<b.length;j++)a[j+k]=mod(a[j+k]-l*b[j]);trim(a);}[a,b]=[b,a];}return a.length===1;}
 let n=0,s=0,ss=0;
 for(let i=0;i<q**d;i++){let u=i,a=[];for(let j=0;j<d;j++){a.push(u%q);u=Math.floor(u/q);}a.push(1);
 if(!gcd(a,a.slice(1).map((c,j)=>c*(j+1)%q)))continue;
 let v=1-d%2;for(let x=0;x<q;x++){let f=1;for(let j=d-1;j>=0;j--)f=(f*x+a[j])%q;v+=chi[f];}
 n++;s+=v;ss+=v*v;
 }
 return [n,s,ss];
}
const out=[];for(const [q,h] of [[3,2],[3,3],[3,4],[5,2],[5,3],[7,2],[7,3]]){
 const d=2*h, [n,s,ss]=census(q,d),[m,t,tt]=census(q,d-1),D=b=>(q-1)*(q**b-(-1)**b)/(q+1);
 const even=q*D(d)+q*(q-1)*(h+1-q*h)+2*q*(1-q)+n, odd=q*D(d-1)+q*(q-1)*(q*(h-1)-h);
 if(ss!==even||tt!==odd||s!==n+q*(1-q)||t!==0||n!==q**d-q**(d-1)||m*q!==n)throw Error(JSON.stringify([q,h,n,s,ss,m,t,tt,even,odd]));
 out.push([q,h,ss,tt,ss/n-tt/m]);
}console.log(out);
~~~
