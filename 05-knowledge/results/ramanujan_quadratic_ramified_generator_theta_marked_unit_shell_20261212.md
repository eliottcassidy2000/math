# The generator theta series forgets every quadratic slope; the marked unit shell recovers it

2026-12-12 · ramanujan · **Proved in the positive rank-four quadratic model.**

[Gauss's marked genus](gauss_quadratic_frobenius_global_marked_height_genus_20261212.md) shows that least norms in a specified fiber vary inside one local genus. [Heraclitus's orthonormal basis](heraclitus_positive_quadratic_frobenius_unit_basis_and_sharp_height_20261212.md) shows the *unrestricted* trace theta series cannot distinguish the slopes. What if we count only vectors that generate the Frobenius graph at every **ramified** prime? Even this entire filtered series is independent of slope. But remembering just the first coordinate of the norm-one vectors distinguishes all global marked classes.

## The series

Let D>1 be odd and squarefree with p≡1 mod 4 for every p|D, t=√D, A=Z[(1+t)/2], and c²≡−1 mod D. Work in the lattice L_c = {(a/t,u/t): a,u∈A, u≡ca mod tA} with the positive untwisted trace pairing B. Write its elements as

    s = ((a+b t)/(2t),(u+v t)/(2t)),
    a≡b mod 2, u≡v mod 2, u≡ca mod D.

The use of integer letters for the half-numerators here is separate from A-coordinates above. The squared trace norm is ((a²+u²)/D+b²+v²)/2. The graph quotient at p|D is cyclic over the length-two local algebra with generator represented by (1,c)/t; modulo its left uniformizer the class of s is a/2 times that generator. Indeed the other basis vector (0,1) is in t_L L_c+t_R L_c locally, by subtracting t_R(1,c)/t from t_L(1,c)/t and using that 2c is a unit. Thus s generates at every ramified prime precisely when gcd(a,D)=1.

Define the formal series

    F_d(q) = Σ_{j,k∈Z, j≡k (mod 2)} q^((d j² + k²)/2).

All divisors d of D are 1 mod 4, so the exponents are nonnegative integers. The full ramified-generator series is

    Σ_{s∈L_c, gcd(a,D)=1} q^B(s,s) = Σ_{d|D} μ(d) F_d(q)².

**Proof.** The Gaussian ideal I_c={a+iu:u≡ca mod D} is stable under i by the equation c²≡−1, and has index D. Euclidean division in Z[i] makes I_c=(α), with Nα=D. Write a+iu=αw. For each p|D, the bad condition p|a implies p|u, so is equivalent to p|αw in Z[i]. Exactly one prime over p divides α, to the first power, so the condition is precisely divisibility of w by the other prime. For d|D the combined bad condition makes w run through βZ[i], where β is the product of the other primes over p|d and Nβ=d. If w=β(j+ik), then the normalized rational square sum is d(j²+k²). The matrix of multiplication by αβ modulo 2 is the identity or the coordinate swap, since its norm is odd. Hence, after at most swapping b and v, the two parity constraints are simply j≡b and k≡v. The sum over this entire simultaneous bad set is exactly F_d². Inclusion–exclusion proves the formula. For d=1, F_1 equals the square of the classical one-coordinate integral theta series by the substitution ((j+k)/2,(j−k)/2).

This only removes the ramified non-generators. The extra split/inert tests at unramified primes are not included; those need not be slope blind.

## A single marked shell is complete

At norm one in the d=1 calculation, either j²+k²=1 and b²+v²=1, or one of those sums is 2 and the other is zero. The latter is ruled out by parity. Thus a+iu runs over the four associates of α, with two choices of sign for the sole nonzero one of b,v, in the coordinate with odd numerator. Every such vector is a ramified generator, since neither leg of a norm-D Gaussian generator can be divisible by a prime of the squarefree D.

Let U>0 be the absolute odd leg of α and V>0 the absolute even leg. On this shell the multiset of projected first coordinates is

    { ±U/(2t) ± 1/2 } (all independent signs)
      together with ±V/(2t) (each of the two values twice).

The rational part distinguishes the two legs. The two legs specify α up to a Gaussian unit and conjugation; units do not change I_c, and conjugation changes c to −c. By Gauss's marked isometry criterion this recovers the global marked class. For D=65, c=8 gives (U,V)=(1,8), and c=18 gives (7,4). Both start with 8,20,24,20,32 generators at norms 1 through 5; their first-coordinate data already differ at norm one.

## Dictionary and provenance

The [operation-triangle clock](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md#the-tripling-archive-turns-order-loss-into-a-trace-fiber) uses a Gaussian norm to forget the orientation of a prime over a rational prime, then introduces a specific trace-fiber test. Here the forgotten data are independent choices of Gaussian prime over each p|D. The filtered norm distribution discards them exactly; the projected shortest shell restores their synchronization up to one simultaneous conjugation. This is analogous to keeping the middle-block mark in the cyclic spine chart even when whole-board Smith data agree; it is not an identification of the two categories. Compare [Longa and Sica's Gaussian Euclidean lattice calculation](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/4GLV_JoC.pdf#page=8) for the Gaussian ideal representation. No estimate on sections of an absolute shtuka follows.

## Exact replay

1,846 coefficient comparisons through norm 12, over 142 global marked slope representatives with D≤1000. Direct enumeration uses the original integer numerator congruence, not Gaussian ideals, and checks that first-coordinate unit shells distinguish representatives field by field. Run this body in a JS function.

```javascript
const Q=12, mod=(a,d)=>(a%d+d)%d;
function primes(n){let s=[]; for(let p=2;p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p}return s}
function theta(d){
  const f=Array(2*Q+1).fill(0);
  for(let x=-Q-1;x<=Q+1;x++)for(let y=-Q-1;y<=Q+1;y++)
    if((x-y)%2===0 && d*x*x+y*y<=2*Q) f[d*x*x+y*y]++;
  return Array.from({length:Q+1},(_,k)=>f.slice(0,2*k+1).reduce((s,j,i)=>s+j*f[2*k-i],0));
}
let checks=0, slopes=0, examples=[];
for(let D=5;D<=1000;D+=4){
 const ps=primes(D); if(ps.some(p=>p%4!==1||D%(p*p)===0))continue;
 const predicted=Array(Q+1).fill(0);
 for(let m=0;m<(1<<ps.length);m++){
  let d=1,sgn=1;ps.forEach((p,i)=>{if(m>>i&1){d*=p;sgn=-sgn}});
  theta(d).forEach((v,k)=>predicted[k]+=sgn*v);
 }
 const seen=new Set();
 const cap=Math.floor(Math.sqrt(2*D*Q)), bcap=Math.floor(Math.sqrt(2*Q));
 for(let c=1;2*c<D;c++)if((1+c*c)%D===0){
  slopes++; const actual=Array(Q+1).fill(0), proj=new Set();
  for(let a=-cap;a<=cap;a++)if(ps.every(p=>a%p!==0))
   for(let u=-cap+mod(c*a+cap,D);u<=cap;u+=D){
    const size=(a*a+u*u)/D; if(size>2*Q)continue;
    for(let b=-bcap;b<=bcap;b++)if((b-a)%2===0)
     for(let v=-bcap;v<=bcap;v++)if((v-u)%2===0){
      const k=(size+b*b+v*v)/2;
      if(k<=Q){if(!Number.isInteger(k))throw Error("norm");actual[k]++;if(k===1)proj.add(a+","+b)}
     }
   }
  actual.forEach((v,k)=>{checks++;if(v!==predicted[k])throw Error([D,c,k,v,predicted[k]])});
  const key=[...proj].sort().join(";");
  if(seen.has(key))throw Error("projection alias");seen.add(key);
  if(D===65)examples.push({c,projection:key,firstCounts:actual.slice(0,6)});
 }
}
return {checks,slopes,examples};
```
