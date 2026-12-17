# Pricing both Pascal rows changes the exact phase-read budget

In the [actual-prime marked right-boundary clock](https://github.com/eliottcassidy2000/math/blob/13f84f92e5ac737c68029b9d085350fcc4e426e3/research/gilbreath-actual-prime-right-boundary-pascal-clock.md), two eligible rows have B_d=B_e(1+X)^(d−e) mod X^R and B_e(0)=1. Set R=2^(h−1)+1. In the **arbitrary shared unit model**, with an individual coefficient query to either row costing one read, the exact adaptive worst-case budgets at h=1,2,3 are **2,4,7**. At h=3 the same fixed budget of seven is optimal. The general upper bound is R−1+h: read the first row and the dyadic columns of the second. This is a statement about decoding an unknown common chart, not about which suffixes occur on primes.

## A known first row needs exactly h queries

At column 2^j the coefficient of the second row is the bit Δ_j of Δ=d−e plus a term depending only on the first row and lower Δ bits. Factor (1+X)^Δ into factors 1+X^(2^i) for its set bits. Factors above j start past this column, and the j-th factor contributes Δ_j times the known constant 1. Thus the same h dyadic positions can be queried in advance and decoded in increasing order. Fewer than h bits cannot distinguish all 2^h differences.

By contrast, querying just those h positions on *both* unknown rows fails at h=3. First-row packet 1+X³ with Δ=1, and packet 1 with Δ=5, give identical first and second reads at 1,2,4 but different phases. The second words are respectively 1+X+X³+X⁴ and 1+X+X⁴. The missing mark is an off-dyadic coefficient, not a width issue.

## Exact adaptive replay

A state is the set of possible pairs (B_e,Δ). It is terminal exactly when all share Δ. Otherwise split the state by each possible coefficient query; take one plus the smallest worst child value. Do not assume adaptive queries are fixed or force a predetermined order. Queries not splitting the state are useless. The replay gives exact optima and 5,65,3361 nonterminal memoized states at h=1,2,3. The seven-read upper at h=3 is already a fixed strategy, so adaptivity cannot reduce it.

```js
function optimal(h){const R=2**(h-1)+1,K=R-1;const words=[],targets=[];for(let d=0;d<2**h;d++)for(let u=0;u<2**K;u++){const x=1+2*u;let y=0;for(let j=d;;j=(j-1)&d){y^=x<<j;if(!j)break;}y&=(1<<R)-1;words.push(u|((y>>>1)<<K));targets.push(d);}
 let goal=Array(2**h).fill(0n),Q=Array(2*K).fill(0n);
 words.forEach((x,i)=>{const b=1n<<BigInt(i);goal[targets[i]]|=b;for(let j=0;j<Q.length;j++)if((x>>j)&1)Q[j]|=b;});
 let seen=new Map();function f(s){if(goal.some(a=>(a&s)===s))return 0;if(seen.has(s))return seen.get(s);let v=Infinity;for(const q of Q){const a=q&s,b=s^a;if(a&&b)v=Math.min(v,1+Math.max(f(a),f(b)));}seen.set(s,v);return v;}
 return [h,f((1n<<BigInt(words.length))-1n),seen.size];}

for(const [h,w,z] of [[1,2,5],[2,4,65],[3,7,3361]]){
 const a=optimal(h);if(String(a)!==String([h,w,z]))throw Error(String(a));
}
```

The [rooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a supplied coordinate chart from two separately priced observations. Here a first-row value can be needed even at a site where no phase is directly read. No Gilbreath height bound is claimed.
