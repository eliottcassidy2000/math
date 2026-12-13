# The divisor budget on square-sum ports: sharp ambiguity growth and cheaper forest labels

Start from two cards in the atlas, not from the common numerals: [contraction ports](https://github.com/eliottcassidy2000/abstract-structures/blob/649bd118fda70aa9f04a5eb55f52fdf357070266/concepts/square-sum-endpoints/metagraph-contraction-ports.md) explain that a square-sum path can conceal the swap of two internal vertices if both guards are common neighbors, while [induced forest compilation](https://github.com/eliottcassidy2000/abstract-structures/blob/921dc966de759d03bc915ee34d94401b588f2715/concepts/square-sum-endpoints/induced-square-forest-with-prescribed-ranks.md) treats those common neighbors as unwanted placements. The same factorization prices the two jobs in opposite directions.

## 1. Sharp maximal order of local seam ambiguity

Let Q_N have vertices 1,...,N and an edge for a square sum, and let M(N) be the maximum number of common neighbors of an **adjacent** pair a<b. Then
```
log M(N) = (log 2 + o(1)) · log N / log log N.
```
Consequently the maximum number of unordered two-guard registers on a single square edge is binom(M(N),2), with leading coefficient 2 log 2 in the same scale. Both orders of the middle edge work for each local register. This does **not** say every register extends to a Hamilton path of the full consecutive host. The [sharp first Hamilton seam at 118](https://github.com/eliottcassidy2000/math/commit/ac68690b63eaee4da8683028a52d03b64c0f8000) is a separate exact result.

Write d=b−a. A common neighbor c gives roots u,v>0 with c+a=u² and c+b=v². Thus (v−u)(v+u)=d, and every common neighbor gives a distinct divisor pair. So M(N)≤max_{d<N} τ(d)/2. The upper bound is [Wigert's maximal order, as stated by Nicolas and Robin](https://doi.org/10.4153/CMB-1983-078-5).

For the lower bound, let D be the product of the first k primes ≥5, let P be the largest such prime, and set d=9D. Take the smallest odd s with s²>d and put a=(s²−d)/2, b=a+d. This places an actual square edge at a,b with a positive and O(√D), rather than just providing a difference d. A uniformly chosen divisor of D has log equal to a sum of independent Bernoulli choices with mean log D/2 and variance at most k(log P)²/4. With w=ceil(√k)log P, Chebyshev and divisor complementation put at least 3·2^k/8 distinct divisors f in [√D exp(−w),√D]. For each take g=9D/f, u=(g−f)/2, v=(g+f)/2 and c=u²−a. Oddness makes both roots integers. Since f≤√D, u≥4√D, so c is positive; and since f≥√D exp(−w), c≤(81/4)D exp(2w). All are distinct since u decreases with f. The auxiliary factor 9 keeps the roots away from zero without sacrificing the concentration of divisors. Removing a or b costs at most two candidates.

Thus N_k=100D P^(2 ceil(√k)) contains at least 3·2^k/8−2 neighbors of a,b. The prime number theorem gives log D∼k log k and w=o(k log k); hence log N_k/log log N_k∼k and consecutive log N_k have ratio tending to one. Monotonicity extends the bound from this sequence to all N.

## 2. A smaller cap for any prescribed-rank induced forest

Keep the atlas construction but use the sharp divisor bound rather than a fixed quarter-power: **every forest on n vertices with any prescribed rank ordering has a distinct positive induced square-sum labeling with largest label n^(4+o(1))**. An explicit asymptotic choice is [M,2M] for M a multiple of n just above
```
n^4 exp((8 log 2 + epsilon) log n / log log n)
```
for any fixed epsilon>0. Reserve one interval of M/n labels per rank, root the components and assign parents before children. A child of a already labeled in [M,2M] has at least √M/(4n)−1 square candidates in its interval, by counting the roots of sums between 2M and 4M. Each previously labeled nonparent b deletes at most max_{d≤M}τ(d) of these candidates by the same factorization as above. The chosen M makes √M/(4n)−1 bigger than (n−1)max τ(d); the factor 8 log 2 comes from comparing its square root with the divisor maximum at M. A root needs no contact, and its interval has M/n points, of which previous vertices rule out at most 2n√M. This is smaller than M/n. Picking any remaining point keeps the rank order and induces exactly the forest. This pays a smaller universal budget for Euler's compiler, not for the consecutive-label problem.

A counting obstruction puts the lower bound for any *universal* such cap at (1/e+o(1))n². Fix the rank order 1,...,n. Each n-subset of [B] induces only one ordered graph, while Cayley's formula gives n^(n−2) labeled trees. Thus binom(B,n)≥n^(n−2), and binom(B,n)≤(eB/n)^n yields the bound. The optimum exponent between 2 and 4 remains open; the earlier quadratic construction for the zigzag path is a much narrower statement than arbitrary forests and ranks.

## Exact construction spot check (Node)

```js
console.log((()=>{
const primes=[5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n];
function make(k){
 let D=1n,divs=[1n];for(const p of primes.slice(0,k)){D*=p;divs=divs.concat(divs.map(x=>x*p));}
 const e=2n*BigInt(Math.ceil(Math.sqrt(k))),R=primes[k-1]**e,N=100n*D*R;
 const d=9n*D;function sqrt(x){let a=0n,b=x+1n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=x)a=m;else b=m;}return a;}
 let s=sqrt(d)+1n;if(!(s&1n))s++;
 const a=(s*s-d)/2n,b=a+d;
 if(!(1n<=a&&a<b&&b<=N&&a+b===s*s))throw Error("edge");
 const C=new Set();for(const f of divs)if(f*f<=D&&f*f*R>=D){
  const g=d/f,u=(g-f)/2n,v=(g+f)/2n,c=u*u-a;
  if(c===a||c===b)continue;
  if(!(1n<=c&&c<=N&&c+a===u*u&&c+b===v*v))throw Error("guard");
  C.add(c);
 }
 if(BigInt(C.size)+2n<3n*(1n<<BigInt(k))/8n)throw Error("tail");
 return [k,a.toString(),b.toString(),C.size];
}
return primes.map((_,i)=>make(i+1));
})());
```
