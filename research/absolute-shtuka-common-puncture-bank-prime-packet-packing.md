# The common puncture bank is a prime-packet packing problem

The [all-chart Smith theorem](https://github.com/eliottcassidy2000/math/blob/b825236772bd528c83cea8c0fa4973aa45316a88/research/absolute-shtuka-all-subsets-newton-puncture-smith-arithmetic-progressions.md) and [Riemann's falling-factorial proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/48384881823c7b19bf4ac7599fbf25ec8a942cad/notes/equispaced-all-charts-smith-falling-factorial.md) allow one maximizing chart per Newton order when p is fixed. To use the same physical charts at every prime, freeze the order k after all lower Newton constraints have been certified. Put r=t−1 and k>=r. Each read is a chart anchored at mark k with r earlier marks, all with the same spacing M. The residual is zero at those earlier marks, so the chart asks that c_k be divisible by M^r times the product of its r distances in index units. Call the minimum number of such charts B_r(k). This is a stagewise minimum, not a claim of optimality for an unrestricted bank mixing Newton orders.

**Exact reduction.** Set H=lcm of all products of r distinct integers from 1 through k. A bank is sufficient iff the lcm of the selected products is H. Equivalently, for every prime p<=k, some chosen r-set attains the largest sum of r p-valuations. This criterion is necessary even for actual reports: if the sampled lcm is smaller, prescribe that smaller number times M^r at k after zero reports on the prefix. All chosen charts pass and at least one omitted chart does not. For r=1 and k>=2, B_1(k)=π(k): the top powers p^floor(log_p k) all exceed sqrt(k), so no distance can carry two of them. Choosing the powers themselves attains the bound.

**General asymptotic.** Fix r and let k grow with k>r². For each prime p>sqrt(k) a single chart that certifies it must devote j=min(r,floor(k/p)) entries to distinct multiples of p. Different such primes cannot share an entry, since their product exceeds k. Conversely choose any j multiples for each prime and put whole prime packets in charts of capacity r. This certifies all the large primes. The exact large-prime optimum is therefore a bin-packing number for packet sizes j. Adding one tailored chart per prime<=sqrt(k) finishes the bank, so the large-prime estimate differs from B_r(k) by at most π(sqrt(k)).

Let patterns be the nonnegative integer r-tuples a with Σ_j j a_j<=r. Give a pattern nonnegative weight x_a. The prime number theorem says that, in units k/log k, the size-j supplies tend to 1/[j(j+1)] for j<r and to 1/r for j=r. Minimize Σ_a x_a subject to covering those supplies with patterns. This finite linear program gives the exact leading constant. Indeed the integral pattern optimum is between the real-valued optimum and the optimum rounded up per pattern. Scaling and perturbing supplies changes the optimum by at most the total absolute supply perturbation (use singleton patterns). Thus rounding and the small primes are both lower order.

For triples (r=2) the coefficient is 1/2+(1/2)/2=3/4. For four-site charts (r=3) it is 1/3+1/6+(1/2−1/6)/3=11/18: pair each two-slot packet with a singleton and pack the rest of the singletons in threes. This attains the total-slot lower bound. A chart per prime is unnecessarily expensive, but the required common bank is still unbounded even when each prime individually needs just one chart.

## Exact finite controls

At k=24,25,42,89, the minima for triples are 7,7,11,19, and for four-site charts they are 6,6,9,16. The replay below enumerates every product, records which primes reach full depth, discards dominated masks, and takes the exact set-cover minimum by branching on an uncovered prime. Numerical echoes are just indices here; the prime-packet disjointness is the proof.
```js
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1}
function minbank(k,r){
const ps=Array.from({length:k},(_,i)=>i+1).filter(prime),V=Array.from({length:k+1},(_,d)=>ps.map(p=>{let z=0;while(d&&d%p===0){d/=p;z++}return z;})),T=ps.map((p,i)=>V.slice(1).map(v=>v[i]).sort((a,b)=>b-a).slice(0,r).reduce((a,b)=>a+b,0));
let masks=new Map();
function go(xs,at){if(xs.length<r){for(let d=at;d<=k-(r-xs.length-1);d++)go([...xs,d],d+1);return}
let mask=0n;for(let i=0;i<ps.length;i++)if(xs.reduce((v,d)=>v+V[d][i],0)===T[i])mask|=1n<<BigInt(i);if(mask&&!masks.has(mask))masks.set(mask,xs)}
go([],1);
const arr=[...masks.keys()].filter(a=>![...masks.keys()].some(b=>a!==b&&(a&b)===a));
const bank=ps.map((p,i)=>arr.filter(a=>a&(1n<<BigInt(i)))), memo=new Map([[0n,[]]]);
function solve(need){if(memo.has(need))return memo.get(need);let i0=-1;for(let i=0;i<ps.length;i++)if((need&(1n<<BigInt(i)))&&(i0<0||bank[i].length<bank[i0].length))i0=i;let best=null;for(let m of bank[i0]){let z=solve(need&~m);if(!best||z.length+1<best.length)best=[m,...z]}memo.set(need,best);return best}
let b=solve((1n<<BigInt(ps.length))-1n);return [k,r,b.length,b.map(m=>masks.get(m)),ps.length,memo.size];}
for(const [r, expected] of [[2,'7,7,11,19'],[3,'6,6,9,16']]){
 if([24,25,42,89].map(k=>minbank(k,r)[2]).join()!==expected)throw Error('minimum');
}
```

This is a simultaneous finite integer chart bank for a specified Newton read, not comparison of Frobenius across primes.
