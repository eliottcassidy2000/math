# Between 0.0401% and 0.0411% of primes hit a nonordinary short double

For numerator 4, the natural density **within the primes** of a prime p admitting at least one nonordinary Type II double with smaller scaled denominator Y<p lies strictly between **0.0401% and 0.0411%**. Thus more than 99.9589% of primes have no such double. This is not about ordinary doubles, Type I, or existence of one witness.

Use the [complete inverse ladder](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md), the [one-parameter divisor sum](https://github.com/eliottcassidy2000/math/blob/43dc90d37c6496d0f020073fd9f0227c67cbb389/research/erdos_straus_pell_fiber_divisor_summatory_and_haar_tail_20261214.md), and the [prime transfer in total variation](https://github.com/eliottcassidy2000/math/blob/ac45ef49da49d8128e1d2463624eb8e01a94d066/research/erdos_straus_pell_tail_actual_primes_20261214.md). The last result identifies the density in question with the union probability for compatible uniform profinite **units**. The unit mark matters: a reduced class has mass 1/φ(q), not 1/q.

## Finite cylinder bound

Write B=16h, s_0=v_0=1 and iterate (s,v)→(s+Bv,v+s+Bv). At level j and parameter h the modulus is q=Bsv−1 and the classes are −4gs² mod q for g|h. Keep levels j=1,2,3 through h=300,4,1 respectively. This is a bank of 1776 classes.

For two classes r mod q and t mod d, their cylinder intersection is empty unless r≡t mod gcd(q,d). Otherwise its probability is exactly φ(gcd(q,d))/(φ(q)φ(d)), since both classes are reduced. Classes in the same fiber are disjoint. This is an exact CRT test, not an independence approximation.

Rounding outwards on scale 10^16, the sum of probabilities is between 4017626689307 and 4017626691083 in those units, and the pair-intersection sum is at most 398223196. Two-term Bonferroni and the union bound put the finite union between 0.0004017228466111 and 0.0004017626691083.

## Certified infinite remainder

Every q is odd and φ(q)≥(4/5)q^(4/5): for primes ℓ≥5, ℓ−1≥ℓ^(4/5), powers only improve that ratio, and the single factor at ℓ=3 costs at most a factor 5/4. The recurrence gives s_j,v_j≥B^j+1 for j≥1, so q≥B^(2j+1). Put a_j=4(2j+1)/5. The mass at level j from h>H is consequently at most
```
(5/4)16^(−a_j) Σ_(h>H) τ(h) h^(−a_j).
```
The inequality Σ_(h≤x)τ(h)≤x(1+log x) follows by summing floor(x/d). Partial summation, discarding the negative lower boundary term, bounds the tail sum by
```
a H^(1−a) ((1+log H)/(a−1) + 1/(a−1)^2).
```
At levels 1,2,3 the resulting contributions are <7.4e−6, 1.1e−6, 0.34e−6. These inequalities can be checked with log 300<6, log 4<7/5 and rational bounds on fifth roots by raising to the fifth power. For j≥4 sum the full ζ(a_j)², using ζ(a)≤1+1/(a−1) and a geometric series of ratio 16^(−8/5): the result is <4e−9. Thus the omitted union mass is <9e−6. Adding it to the finite upper bound proves the claimed interval, while the finite lower bound already suffices. No pair intersection outside the finite bank is needed.

## Exact finite check

```js
const m=4,H=[0,300,4,1],S=10n**16n;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function phi(n){let z=n;for(let p=2;p*p<=n;p+=p===2?1:2)if(n%p===0){z-=z/p;while(n%p===0)n/=p;}return n>1?z-z/n:z;}
function ds(h){const a=[];for(let i=1;i*i<=h;i++)if(h%i===0){a.push(i);if(i*i<h)a.push(h/i);}return a;}
const A=[];for(let j=1;j<H.length;j++)for(let h=1;h<=H[j];h++){
 let B=m*m*h,s=1,v=1;for(let i=0;i<j;i++){s+=B*v;v+=s;}
 const q=B*s*v-1, f=phi(q);if(!Number.isSafeInteger(q))throw Error("width");
 A.push([q,f,ds(h).map(g=>(q-(m*g*s*s)%q)%q)]);
}
let lo=0n,hi=0n,pairTop=0n,cnt=0;
for(let i=0;i<A.length;i++){
 const [q,f,R]=A[i]; const F=BigInt(f);cnt+=R.length;
 lo+=S/F*BigInt(R.length);hi+=(S+F-1n)/F*BigInt(R.length);
 for(let k=0;k<i;k++){
  const [d,e,T]=A[k],g=gcd(q,d);
  let c=0;
  for(const r of R)for(const t of T)if((r-t)%g===0)c++;
  if(c){const den=F*BigInt(e)/BigInt(phi(g));pairTop+=(S+den-1n)/den*BigInt(c);}
 }
}
console.log({cnt,lo:String(lo),hi:String(hi),pairTop:String(pairTop),bonf:String(lo-pairTop)});

```

The archive's [marked seam cycle compatibility](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md) is a useful comparison: each component counts local states, but common marks decide which can coexist. Here the common marks are residues on gcds and their exact intersection weights, not independent frequencies.
