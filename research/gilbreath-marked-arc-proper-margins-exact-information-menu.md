# Which proper margins see the marked Gilbreath transport cut?

The [marked odd three-loss transport obstruction](https://github.com/eliottcassidy2000/math/blob/4dd774611c0b89c342007abcd00ab46bfb6f84ab/research/gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md) needs A to contain at least B*=172872095063 of the N=345744867380 starting prime labels. Here W=255255, u=p/4, and A uses the original marked cut at 5141 and threshold 127627. That earlier work shows exact integer histograms can fool every proper CRT margin. The calculation below gives **the best low-cost margins** and the exact smallest RMS invisible deviation in the real histogram relaxation.

Work with the uniform probability measure on the M=92160 unit classes and f=1_A−46071/M. With the independent six CRT coordinates, let E_S denote expectation onto the coordinates in S. Decompose f into the orthogonal pieces f_S that depend on S and have zero conditional average whenever a coordinate of S is dropped. Observing the complete residue histogram at a divisor with factors S preserves all and only components indexed by subsets of S. With several such reports, take the union of those downsets, not their sum. The squared L² projection norm is the sum of the corresponding squared component norms.

## Exact finite menu

One full proper-wheel histogram with modulus 85085 (drop 3) sees the most centered signal, **33.3312%** of the total squared norm. The exact optimal menus of maximal proper margins are:

| number of full proper margins | optimal dropped primes, one per margin | retained squared norm |
|---|---|---:|
| 1 | 3 | 33.3312% |
| 2 | 3,5 | 39.9984% |
| 3 | 3,5,7 | 42.8549% |
| 4 | 3,5,7,11 | 43.8934% |
| 5 | 3,5,7,11,13 | 44.6121% |
| 6 | 3,5,7,11,13,17 | 45.0193% |

All six together still miss about **54.9807%** of the squared centered arc indicator. This is a uniform-measure L² quantity, not the realized amplitude of any character sum on primes. It is no contradiction that an exact count on A itself is just one binary test. To optimize by number of complete margins, it suffices to check subsets of the six maximal ones, since enlarging a divisor can only enlarge the retained subspace. The ordering by the dropped primes above is a result for this cut, not a general greedy law.

## Sharp invisible RMS needed to cross the obstruction

Let the empirical density relative to uniform be 1+h. Suppose all proper histograms are exactly uniform, permitting real masses. Then h is in the top CRT subspace. Write g=Proj_top f, with squared norm 77829449/566231040 (independently replayed below), and δ=B*/N−46071/M = 0.00009667683705…. Any density satisfying the required cut count must have
```
||h||₂ ≥ δ / ||g||₂ = 0.0002607637944… .
```
Cauchy–Schwarz gives the lower bound, and h=δg/||g||₂² attains it. It is a legitimate nonnegative real density: every centering operator has sup norm at most two, so ||g||∞≤64, while δ/||g||₂²<0.001. This is the exact least RMS height of the invisible perturbation, not an integer rounding assertion or evidence that actual primes exhibit it. If proper margin estimates rather than exact equalities are available, orthogonality allows their errors to be budgeted separately before the remaining top-conductor term is charged.

## Replay

For each S, if C_a is the marked-arc unit count in CRT cell a, the numerator of ||E_S 1_A||² with common denominator M² is (∏_(p∈S)(p−1))∑ C_a². Subset Möbius subtraction gives squared orthogonal component norms; the same integer numerators price every menu.

```js
const ps=[3,5,7,11,13,17], W=255255,phi=92160,cut=5141,start=127627,n=64;
const A=[];
for(let u=1;u<W;u++){
 const t=ps.map(p=>u%p);
 if(t.every(Boolean)&&(u-cut+W)%W>=start)A.push(t);
}
if(A.length!==46071)throw Error("arc");
const size=m=>{let c=0;for(;m;m&=m-1)c++;return c;};
const raw=[], top=[], ranks=Array(7).fill(0n), maxima=Array(7).fill(null);
for(let m=0;m<n;m++){
 const inds=ps.map((_,i)=>i).filter(i=>m>>i&1), d=inds.reduce((z,i)=>z*(ps[i]-1),1);
 const cnt=new Uint32Array(d);
 for(const t of A){let key=0;for(const i of inds)key=key*(ps[i]-1)+t[i]-1;cnt[key]++;}
 let k=0n;for(const a of cnt)k+=BigInt(a)**2n;
 raw[m]=k*BigInt(d);
 top[m]=raw[m];for(let b=(m-1)&m;m&&b!==m;b=(b-1)&m){top[m]-=top[b];if(!b)break;}
 const j=size(m);ranks[j]+=top[m];if(!maxima[j]||raw[m]>maxima[j][1])maxima[j]=[m,raw[m]];
}
const centered=BigInt(A.length)*(BigInt(phi)-BigInt(A.length));
if(ranks.slice(1).reduce((a,b)=>a+b,0n)!==centered)throw Error("decomposition");
const gcd=(a,b)=>b?gcd(b,a%b):a;const frac=(a,b)=>[a/gcd(a,b),b/gcd(a,b)].join("/");

const bat=[];
for(let z=1;z<=6;z++){let mx=-1n,bm=0;for(let m=1;m<n;m++)if(size(m)===z){
  let w=0n;for(let S=1;S<n;S++)if((S&m)!==m)w+=top[S];
  if(w>mx){mx=w;bm=m;}
}
bat.push([ps.filter((_,i)=>bm>>i&1).map(p=>W/p),frac(mx,centered),Number(mx)/Number(centered)]);}
const N=345744867380n,Bstar=172872095063n, num=Bstar*BigInt(phi)-N*BigInt(A.length),
delta=Number(num)/Number(N*BigInt(phi)),energy=Number(top[63])/phi**2;
console.log({bat, order:ranks.slice(1).map(x=>Number(x)/Number(centered)),delta,rms:delta/Math.sqrt(energy),amp:delta/energy,energy});
```
