# Exact phase order from the composite Dickson factor degrees

This completes the *local* factor pattern behind the [operation-torus cubic trace gate](../../research/operation-torus-cubic-trace-artin-gate.md). Ramanujan's [prime-power index note](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md) reads whether every root or no root is rational at eligible odd powers. The stronger local read counts degrees of all factors, at arbitrary composite d whether or not d divides the carrier order. No new prime-density or Artin claim.

Let p be odd and s in F_p. Let rho, rho^(-1) be the roots of Y²−sY+1. For noncentral rho let eps=+1 if rho^p=rho and −1 otherwise, T=p−eps, and h=ord(rho). For d prime to p, the number of irreducible factors of degree k in D_d(X)−s is

  (1/k) sum_(m/gcd(m,d)=h, ord_m(eps·p)=k) phi(m)/phi(h).

The sum is finite: m divides dh. To prove this, write a polynomial root as z+z^(-1) with z^d=rho. These traces are distinct because a collision via inversion would require rho=rho^(-1). Roots z of exact order m occur precisely when m/gcd(m,d)=h. On generators of the cyclic groups of orders m and h, the power map is surjective with uniform fibers, so there are phi(m)/phi(h) of them. The trace of z is rational over F_(p^k) iff z^(p^k)=z or z^(-1). Raising to the dth power forces the sign to be eps^k, since rho is noncentral. Thus the exact trace degree is ord_m(eps·p). Counting Frobenius orbits proves the formula.

## Eligible composite levels and whole-period recovery

If d divides T, each z satisfies z^(eps·p−1)=rho^(eps·T/d). Its successive epsilon-twisted Frobenius powers multiply the root by powers of the same unit, since eps·p≡1 modulo h. All factors have the same degree

  h/gcd(h,T/d) = d/gcd(d,T/h).

This distinguishes partial loss at a composite level, even when the rational-root count is zero. In particular at d=T, D_T(X)−s consists of precisely T/h irreducible factors, each of degree h: the exact phase order is the common factor degree. That is a structural readout, not a claim that factoring a degree-T polynomial is an efficient order algorithm. The eligible prime case reduces to the earlier split/irreducible dichotomy.

Outside eligibility mixed degrees really occur. At p=17 take rho=3 and s=9; h=16. D_16(X)−9 is irreducible. D_5(X)−9 has one linear and one quartic factor.

## Central and characteristic-p factors

For rho=±1, set h=ord(rho)=1 or 2 and use the same list of m, but trace degree becomes the least k≥1 with p^k≡±1 mod m. The m>2 generators pair under inversion, so there are phi(m)/2 distinct traces, each a double root. For m=1 or 2, the single trace is simple. In detail, the Laurent identity D_d(z+z^(-1))−s=(z^d−rho)^2/z^d proves the double multiplicity away from z=±1. At z=±1 the trace map has quadratic ramification, leaving multiplicity one. For a general d=p^a d_0, D_d(X)−s=(D_(d_0)(X)−s)^(p^a) over F_p; multiply all multiplicities by p^a.

## Exact replay

The following JS checks 1,371 cases against polynomial gcds with X^(p^r)−X, not against another trace enumeration. Each gcd degree counts distinct roots defined over F_(p^r). Central multiplicities follow from the Laurent proof above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>{let c=0;for(let i=1;i<=n;i++)c+=gcd(i,n)===1;return c};
const ord=(a,n,sign=false)=>{let x=1%n;for(let j=1;;j++){x=(x*a%n+n)%n;if(x===1%n || sign&&x===(n-1)%n)return j}};
function run(p,s,d,eps,h){
 const mod=x=>(x%p+p)%p;
 const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a};
 const del=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)-(b[i]||0))));
 const mul=(a,b)=>{const c=Array(a.length+b.length+1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);return trim(c)};
 const rem=(a,b)=>{a=[...a];const inv=Array.from({length:p},(_,j)=>j).find(j=>mod(j*b.at(-1))===1);while(a.length>=b.length){let m=a.length-b.length,k=a.at(-1)*inv;for(let i=0;i<b.length;i++)a[i+m]=mod(a[i+m]-k*b[i]);trim(a)}return a};
 const g=(a,b)=>b.length?g(b,rem(a,b)):a;
 let a=[2],b=[0,1];
 for(let i=1;i<d;i++)[a,b]=[b,del([0,...b],a)];
 const f=del(b,[s]);
 const counts={};
 for(let j=1;j<=d;j++){if(d%j)continue;const m=h*j;if(m/gcd(m,d)!==h)continue;const central=h<=2;const k=ord(eps*p,m,central);counts[k]=(counts[k]||0)+phi(m)/phi(h)/(central&&m>2?2:1);}
 if(h>2&&Object.values(counts).reduce((a,b)=>a+b,0)!==d)throw Error('wrong mass');
 let x=rem([0,1],f);
 for(let r=1;r<=d;r++){let z=[1];for(let j=0;j<p;j++)z=rem(mul(z,x),f);x=z;const got=g(f,del(x,[0,1])).length-1;const want=Object.entries(counts).reduce((v,[k,c])=>v+(r%k===0?c:0),0);if(got!==want)throw Error(JSON.stringify({p,s,d,eps,h,r,got,want}));}
 return counts;
}
let count=0;
for(const p of [3,5,7,11,13,17,19,23]){
 const mod=x=>(x%p+p)%p;
 for(let s=0;s<p;s++){

  const eps=Array.from({length:p},(_,i)=>i).some(i=>mod(i*i)===mod(s*s-4))?1:-1;
  let i=1,u=2,v=s;
  while(v!==2){[u,v]=[v,mod(s*v-u)];i++;if(i>p+1)throw Error('order')}
  for(const d of new Set([...Array.from({length:14},(_,i)=>i+1),p-eps]))if(d%p){run(p,s,d,eps,i);count++;}
 }
}
console.log({count,p17_D16:run(17,9,16,1,16),p17_D5:run(17,9,5,1,16)});

```
