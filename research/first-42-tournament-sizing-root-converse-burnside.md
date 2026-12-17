# Tournament sizes: two perspective laws and a unique size-five peak

The [change-of-size atlas](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) distinguishes rooted types from ordinary tournament types. Let t_n be the ordinary isomorphism count, r_n the rooted count, and s_n the self-converse count. The number of converse pairs is (t_n−s_n)/2 and the merged count is (t_n+s_n)/2.

**Exact adjacent-size read.** Over each isomorphism class T at size n, the rooted extensions at size n+1 are in bijection with Aut(T)-orbits of its subsets: delete the distinguished new vertex and remember its out-neighbors. Thus
```
r_(n+1) = Σ_T (1/|Aut T|) Σ_{g∈Aut T} 2^c(g),
```
where c(g) is the number of vertex cycles. This is the exact metagraph read for rooted extensions. It is not an unrooted count, since deletion of the root remembers its position. For the unrooted sequence (t_{n+1}/t_nsim2^n/(n+1)), while (r_{n+1}/t_nsim2^n).

**Odd/even converse rule.** No even-order tournament has a self-converse rooted type. Each odd-order self-converse tournament class has exactly one *automorphism orbit of roots* for which the rooted type is self-converse. There may be several physical vertices in that orbit. It follows that the count of rooted self-converse types is 0 at even orders and s_n at odd orders.

**Unique peak at five.** Among orders having at least one non-self-converse pair, the ratio of self-converse isotypes to converse pairs has unique global maximum **4** at n=5. There are twelve ordinary types, eight self-converse and two unordered pairs, hence ten merged types. The foundational perspective sequence at sizes 3,4 is indeed 4,12; at 5 it is 48, not a linear continuation.

## Burnside proof

A permutation can stabilize an orientation only if its vertex cycles have all odd lengths: an even cycle contains a diametric edge swapped by a power. Conversely with all cycles odd, every unordered edge orbit has no reversal and one initial bit is free. With lengths ℓ_i, the number of such orbits is
```
e = Σ_i (ℓ_i−1)/2 + Σ_(i<j) gcd(ℓ_i,ℓ_j).
```
Sum 2^e/z over partitions into odd lengths, where z=∏ ℓ^{a_ℓ} a_ℓ!, for t_n. Insert the factor a_1 for r_n since that many roots are fixed.

For isomorphism to the converse, follow a whole edge orbit under the candidate permutation; an odd orbit must return with endpoints swapped, and an even orbit must return without a swap. An odd vertex cycle of length >1 therefore fails on its internal edges. An even vertex cycle must have length 2 mod4, since its antipodal edge returns swapped after half its length. Two fixed vertices are impossible (their edge would be fixed without a swap). These conditions suffice: between distinct cycles every edge orbit has even length and no endpoint swap. Thus the anti-fixed sum uses parts 2 mod4 and at most one singleton, exponent Σ floor(ℓ_i/2)+Σ gcd, still with 2^e/z. Burnside on the permutation group times the converse involution identifies this sum as s_n. The rooted anti-fixed sum inserts a_1, zero for even n and identically one for odd n. At odd n each reversing permutation has a fixed vertex, so each unrooted self-converse type contributes at least one rooted self-converse class. Equality of the totals shows it contributes exactly one.

For the all-size maximum, the cycle sum gives (t_n,s_n) for 4≤n≤11:
```
4 4 2
5 12 8
6 56 12
7 456 88
8 6880 176
9 191536 2752
10 9733056 8784
11 903753248 279968
```
At n≤3 there are no converse pairs. For n≥12, an anti-fixing permutation has at most floor(n/2) length-one edge orbits (swapped edges from transpositions); all other orbits have at least two edges. Hence s_n/t_n ≤ n!·2^{-(binom(n,2)−floor(n/2))/2} < 4/5. At n=12 the bound is 12!/2^30 < 1/2. Its ratio at the next order is at most (n+1)2^{-(n−1)/2}, less than one and decreasing for n≥12. Maximizing s_n/t_n is equivalent to maximizing 2s_n/(t_n−s_n) whenever that denominator is positive.

## Adjacent-size asymptotics with the symmetry budget explicit

For a permutation moving m vertices, all odd cycles, every edge touching the moved set is in an orbit of length at least three. The Burnside loss is therefore at least m(2n−m−1)/3. With at most n^m such permutations and m≥3, the normalized nonidentity contributions total O(n³2^{−n}). This follows from m(2n−m−1)/3 ≥ m(n−1)/3 and a geometric sum. Consequently t_n=2^binom(n,2)/n!·(1+O(n³2^{−n})). In the rooted Burnside sum, a_1/n≤1 gives the same relative error, so r_n=n·2^binom(n,2)/n!·(1+O(n³2^{−n})). Their ratios give the two adjacent-size statements. This uses the full relabeling action, not a claim that all finite tiling fibers are uniform.

## Replay through 43

The code returns ordinary, rooted, self-converse, converse pairs, merged, non-self-converse rooted, and merged rooted counts. It also cross-checks the independent subset extension identity.

```js
const census=(N)=>{
const fac=[1n];for(let i=1;i<=N;i++)fac[i]=fac[i-1]*BigInt(i);
function compute(n){let total=0n,root=0n,cover=0n;function go(left,min,A,z,e){
if(!left){let term=(fac[n]/z)*(1n<<BigInt(e));total+=term;root+=term*BigInt(A.filter(x=>x===1).length);cover+=term*(1n<<BigInt(A.length));return;}
for(let x=min;x<=left;x+=2){
 let t=A.filter(y=>y===x).length;let a=e+(x-1)/2;
 for(const y of A){let g=y,h=x;while(h)[g,h]=[h,g%h];a+=g;}
 go(left-x,x,[...A,x],z*BigInt(x*(t+1)),a);
}}
go(n,1,[],1n,0);if(total%fac[n]||root%fac[n]||cover%fac[n])throw Error("cycle index denominator");
return [total/fac[n],root/fac[n],cover/fac[n]];
}
function anti(n){let s=0n;function go(left,min,A,z,e){if(!left){s+=(fac[n]/z)*(1n<<BigInt(e));return;}for(let x=min;x<=left;x++){if(x!==1&&x%4!==2)continue;if(x===1&&A.includes(1))continue;let a=e+Math.floor(x/2);for(const y of A){let g=y,h=x;while(h)[g,h]=[h,g%h];a+=g;}go(left-x,x,[...A,x],z*BigInt(x*(1+A.filter(y=>y===x).length)),a);}}go(n,1,[],1n,0);if(s%fac[n])throw Error('anti denominator');return s/fac[n];}
const R=Array.from({length:N+1},(_,i)=>compute(i));for(let i=0;i<N;i++)if(R[i][2]!==R[i+1][1])throw Error("root identity");
return R.map(([t,r,z],n)=>{const s=anti(n);return [t,r,s,(t-s)/2n,(t+s)/2n,r-(n%2?s:0n),(r+(n%2?s:0n))/2n].map(String);});
};
const c=census(43);
if(c[5].slice(0,5).join()!=="12,48,8,2,10")throw Error("size 5");
if(c[42][0].length!==209)throw Error("size 42");
console.log(JSON.stringify(c));
```
