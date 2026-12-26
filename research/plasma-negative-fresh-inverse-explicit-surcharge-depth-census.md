# Negative fresh inverse branches: certified reciprocal constant, explicit return surcharge, and full depth bank through ten million

26 December 2026. Strengthens [the negative-path duration-free cap](https://github.com/eliottcassidy2000/each-problem/commit/6445af9c096aed45ab2efec55648abf5eefcadb7) and the discussed physical fresh-rival premium for 110 ascents. The sharper entropy H=H_2(log_3 2) and uniform reciprocal tail were independently obtained as well; here the increment is an explicit absolute constant and the exact literal negative-tree depth census.

Let T_-(u)=(3u-1)/2^v2(3u-1) on positive odd magnitudes. For every finite fresh inverse branch from the negative 5/7 cycle, with all noncycle odd magnitudes z_i>=9, we prove the numerical certificate

    sum_i 1/z_i < 16.173,
    product_i (1-1/(3z_i)) > exp(-28/5).

Consequently for the physical 110 rail x=8^k m-5, y=9^k m-5, any smaller positive odd seed reaching y at odd depth 2k+h with a different last odd predecessor has

    h > [ln(9/8)/ln(3/2)] k + log_(3/2)(u/9) - 15,
    u = terminal negative magnitude of its first 2k inverse operations.

For k>=2 the constant -15 improves to -13. Moreover **all** odd negative magnitudes below ten million have a certified path to one of the three explicit cycles; among those entering at 5, maximum fresh depth is **184**, attained first at 6,820,833. Thus for all k>=93, the same inequality gives h > 0.2904887086... k + 21.333... . This is a uniform explicit lower bound on a longer fresh rival, not its existence.

## 1. Uniform distinct-path shell count, with explicit constants

Use the unaccelerated shortcut map on positive magnitudes, T_-(x)=x/2 when even, (3x-1)/2 when odd. A sequence of distinct odd magnitudes expands into a sequence of distinct shortcut states (a repeated even intermediate would force the same next odd state). Exclude the negative cycle itself; cut before the first cycle vertex. If a final bounded piece were needed, the terminal-step reserve below handles it.

For a finite distinct shortcut path S, let F_S(M) count states <=M. Set M=2^b and consider b forward steps. The last at most b positions do not have a complete b-step successor within S. For the others, each exact parity string at length b corresponds to one residue mod 2^b (standard induction since the odd affine coefficient 3 is odd; the sign of the constant does not matter). Among starts <=2^b there is at most one integer representative of each residue. If a parity string has j ones, the multiplier is 3^j/2^b and its additive carry is nonpositive. When 3^j<=2^(b-1) its endpoint is <=M/2. The endpoints of all such starts are distinct and in S. Thus

    F_S(2^b)-F_S(2^(b-1)) <= L_b+b,
    L_b=sum_{3^j>2^(b-1)} binom(b,j).

In particular the odd fresh states in the dyadic shell number at most min(2^(b-2),L_b+b) for b>=2. This exact shell inequality, including the finite terminal reserve, yields the claimed sharp power-sparsity bound O(M^H/sqrt(log(2M))) by the binomial upper tail, H=H_2(log_3 2)<1. Dyadic summation gives the uniform high reciprocal tail O(W^(H-1)/sqrt(log W)). There is no assumption of independence between actual iterations.

For the explicit constant, every z>=9 lies in a dyadic shell with b>=4. Bound its reciprocal by 2^(1-b). Hence
    sum_i 1/z_i <= sum_{b=4}^infty 2^(1-b) min(2^(b-2),L_b+b).

Up to b=512 compute L_b with integer comparisons of 3^j and 2^(b-1), rounding each contribution upward to a multiple of 10^-10. The total numerator is 161727393156. For the remaining tail use t=5/3 and alpha=log_3 2>63/100, so the Markov weighting gives
    L_b / 2^b <= t^alpha [(1+t)/(2 t^alpha)]^b <= t (97/100)^b.
The last inequality has an exact integer check below. Summing the geometric tail and terminal b/2^b tail, rounded upward at the same precision, costs numerators 181827 and 1. Total <=16.1727574984<16.173. Since ln(1-1/(3z))>=-1/(3z-1)>=-(9/26)/z for z>=9, the negative log product is less than 28/5. All constants are uniform over length and every fresh branch, not a typical path estimate.

```python
from math import comb
S=10**10
def ceil(a,b):return (a+b-1)//b
v=0
for b in range(4,513):
 M=1<<b;j=0;t=1
 while t<=M//2:t*=3;j+=1
 L=sum(comb(b,k) for k in range(j,b+1))
 v+=ceil(S*2*min(M//4,L+b),M)
assert v==161727393156
p,q,r,s=5,3,97,100
assert 3**63<2**100
assert ((p+q)*s)**100*q**63<(2*q*r)**100*p**63
tail=ceil(S*2*p*r**513*s,q*s**513*(s-r))
term=ceil(S*2*514,1<<512)
assert (tail,term)==(181827,1)
assert v+tail+term==161727574984
assert (v+tail+term)*9*5 < S*26*28
```

## 2. Keeping the literal endpoint in the positive rail comparison

For a fresh rival as stated, its first 2k inverse operations from y are also integral when run on negative phase -5: the numerator's difference is divisible by all requisite powers of 3 because y=3^(2k)m-5. The negative phase first inverse edge is not the cycle edge; thereafter it cannot re-enter that cycle (deterministic forward map), cannot repeat a noncycle vertex, and has odd magnitudes >=9. Let their terminal magnitude be u. Total exponent s in these 2k steps satisfies the exact product
    2^s = (u/5) 9^k product_i(1-1/(3z_i)).

The actual positive endpoint is X=2^s m-u. Along the fresh negative branch 3-1/z_i>=26/9, yielding u<=5*2^s(9/26)^(2k). Thus
    X+1 >= [1-5(9/26)^(2k)] (u/5) e^(-28/5) 9^k m.
For every subsequent positive inverse odd operation with exponent >=1, X_new+1 >=(2/3)(X_old+1). If after h more odd operations the seed is smaller than 8^k m-5, its shifted value is <8^k m. It follows
    h ln(3/2) > k ln(9/8)+ln(u/9)+ln[(9/5)(1-5(9/26)^(2k))]-28/5.
For k>=1 the last two terms exceed -15 ln(3/2); for k>=2 they exceed -13 ln(3/2). Exact verification uses e<11/4 (easily obtained from its factorial series) and raises the necessary positive inequality to the fifth power:
```python
for k,C in [(1,15),(2,13)]:
 a=26**(2*k)-5*9**(2*k);b=26**(2*k)
 assert 11**28*(b*5*2**C)**5 < 4**28*(a*9*3**C)**5
```
Hence the explicit retained-endpoint premium.

The endpoint cannot occur at two fresh depths, since its deterministic path first enters the cycle at 5 at exactly that depth. Therefore the minimum such u at depth 2k tends to infinity, and the additional term diverges without a proved uniform asymptotic rate. More quantitatively, for k in [K,2K] and any f(K)->infinity with K/f(K)>=1, at most floor(K/f(K))/2+1 exceptional k have u<K/f(K). Off that exceptional set the extra term is at least log_(3/2)K-log_(3/2)f(K)-O(1). In particular choose f(K)=ln K to replace a fixed fractional loss in the density-one logarithmic term by a loglog loss. This counting argument does not give an effective all-depth lower power.

## 3. Exact negative magnitude bank, full classification below ten million

For every positive odd magnitude u<10,000,000 use exact integers under T_-. Memoize the first entry into the three verified cycles:
    (1), (5,7), (17,25,37,55,41,61,91).
In the 5/7 case retain WHICH named entry vertex is first hit. Only first entry 5 is a fresh inverse branch from 5 without using its cycle edge. A first entry at 7 is a different register; conflating the two would corrupt the depth maximum. No assumption of general negative Collatz convergence: a repeated new cycle or a computation limit would be recorded as unresolved rather than assigned to a known cycle.

All 5,000,000 odd initial values were resolved in the executed exact scan. First entry counts: 280521 at 5 (including 5 itself), 1342628 at 7 (including 7), 3376851 into either other known cycle. Peak observed magnitude 10,180,477,676,467. Below one million the maximum fresh depth is 140 at 709791; below ten million it is 184 at 6820833. For thresholds M in millions the maxima are

    M/10^6 : 1   2   3   4   5   6   7   8   9   10
    depth  : 140 146 149 172 172 172 184 184 184 184

The two record witnesses were also replayed without memoization: 709791 reaches 5 for the first time at 140 odd steps, peak 17069779; 6820833 first reaches 5 at 184 odd steps, peak 191554804207. Thus every fresh inverse endpoint at depth >184 exceeds 10^7, at every depth beyond that (not just within a scanned depth bank). For k>=93 the endpoint term log_(3/2)(u/9) exceeds 34.333..., producing the explicit positive additive surcharge in the theorem.

Reproduction in JS (BigInt for each actual trajectory and exact integer cache labels):
```js
const M=10000000,lim=12000000,D=new Int32Array((lim+1)>>1),root=new Uint8Array(D.length);
const cycles=[[1n],[5n,7n],[17n,25n,37n,55n,41n,61n,91n]];
function step(x){x=3n*x-1n;while((x&1n)===0n)x>>=1n;return x}
for (let C of cycles) for(let i=0;i<C.length;i++) {
 if(step(C[i])!==C[(i+1)%C.length])throw Error("cycle");
 let v=C[i],j=Number(v)>>1;root[j]=v===5n?1:v===7n?2:3;
}
let max=0,record=[],peak=0n,stats=[0,0,0,0],checkpoints=[];
for(let a=1;a<=M;a+=2){
 let x=BigInt(a),path=[],seen=new Set();
 while(x>=BigInt(lim)||root[Number(x)>>1]===0){
  if(seen.has(x)||path.length>=10000)throw Error("unresolved seed "+a);
  seen.add(x);path.push(x);if(x>peak)peak=x;x=step(x);
 }
 let i=Number(x)>>1,r=root[i],d=D[i];
 for(let k=path.length-1;k>=0;k--){
  d++;let y=path[k];
  if(y<BigInt(lim)){let j=Number(y)>>1;root[j]=r;D[j]=d}
 }
 let j=a>>1;stats[root[j]]++;
 if(root[j]===1&&D[j]>max){max=D[j];record.push([a,max])}
 if((a+1)%1000000===0)checkpoints.push(max);
}
if(max!==184||String(peak)!=="10180477676467"||
 String(stats)!=="0,280521,1342628,3376851"||
 checkpoints.join(",")!=="140,146,149,172,172,172,184,184,184,184")
 throw Error("receipt");
console.log(record);
```

Archive connections: the [finite distinct-prefix range theorem](https://github.com/eliottcassidy2000/each-problem/commit/7f103fd78b2867e39572fc60994515248f64b15c) and [negative range transfer](https://github.com/eliottcassidy2000/each-problem/commit/6445af9c096aed45ab2efec55648abf5eefcadb7) supply the target-injective shell principle. The [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) distinguish the first named entry and the total basin. The [critical physical occupation theorem](https://github.com/eliottcassidy2000/math/commit/11e51840ef6918fa6fccba8b64ba72fde62b6675) similarly treats a simultaneous actual trajectory rather than independent words. A complete asymptotic inverse-height census would require further arithmetic control; no ordinary Collatz or negative Collatz convergence claim is made.
