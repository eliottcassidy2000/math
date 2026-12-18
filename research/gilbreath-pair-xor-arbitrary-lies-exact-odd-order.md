# Distinct pair-XOR reads with any fixed lie budget

Extend the [exact one-lie pair-XOR model](https://github.com/eliottcassidy2000/math/blob/fdc0f6696726814f986359c6f879f1f026fc9833/research/ramanujan-gilbreath-pair-xor-one-lie-sharp-graph-budget.md). Let the free sites be split by the apex mask. The total parity is known and trusted, and each physical pair may be read at most once. To correct e arbitrary wrong answers use cut threshold k=2e+1. The same results with k=2e+a+1 correct e lies and a flagged erasures when the erasures count within this same fixed bank. A relevant cut intersects each mask shore in odd cardinality. This follows by subtracting two input boards: the differing edge reports are exactly the cut, the total parities agree iff the total cut shore has even size, and the targets differ iff both mask shores meet it oddly. The exact first moment and parity histogram do not affect the lower bounds: the equal-sum perturbation on any even support from the one-lie proof still works.

## Odd number N of free sites: full formula

Write s for the size of the unique even mask shore. If s=0, the answer is known. If s>0 and k>N−1, recovery is impossible. Otherwise the exact fixed budget is
```
sk/2                   if k≤s−1
sk−s(s−1)/2            if s−1≤k≤N−1.
```
Every complement of a singleton on the even shore is a relevant cut, so each such vertex has degree ≥k. For the first bound each purchased edge counts at most twice. For the second, the sum of degrees on the even shore exceeds the edge count by at most the number of internal edges, at most s(s−1)/2.

At k=1, a matching on the even shore suffices because an odd cut cannot consist of whole matched pairs. For 2≤k≤s−1, use the cycle power on s vertices: join offsets ±1 through ±floor(k/2), adding the antipodal perfect matching for odd k. This is a connected simple vertex-transitive graph of degree k and edge connectivity k. Here is a short proof of the latter fact. If the minimum cut λ were smaller than k, take a smallest nonempty side A of a minimum cut, with |A|≤s/2. Distinct automorphic translates of A are disjoint by cut submodularity: if they meet but differ, their union is proper, and their smaller nonempty intersection would also be a minimum cut. The stabilizer acts transitively on A because the full group acts transitively and meeting translates coincide. Thus every vertex of A has the same nonzero outward degree t, and λ=|A|t≥|A|−1+t≥k, a contradiction. A relevant cut splits the even shore nontrivially, so this graph works.

For k>s−1, take the complete graph on the s marked vertices and join all of them to exactly k−s+1 outside helpers. A split with u∈{1,...,s−1} on one side cuts at least u(s−u)+(k−s+1) min(u,s−u)≥k edges. This attains the second bound. For s=2 the answer is 2k−1, the direct pair plus k−1 two-edge routes through different helpers. In particular, the width-ten mask costs 4e+1 for e≤2 (seven free sites in all); for e=2 the bank is nine pairs, and a third lie is impossible.

## Even N: balanced and low-noise regimes

If both shores are odd, complementing the whole input changes the target without changing any pair read, even at zero noise. If both are even, let s be their smaller size. A mixed two-vertex set is a relevant cut. The sum of the two minimum shore degrees is therefore at least k; summing degrees gives a lower bound sk/2. The same even-shore construction attains it for k≤s−1. In all even-even cases, full-graph feasibility holds iff k≤2(N−2), because any relevant cut has both sides of cardinality at least 2, and each mixed pair realizes equality in the complete graph. This leaves the intermediate minimal-cost even-even problem when the smaller shore is too short for a k-regular graph.

This solves an information budget for the marked apex parity, not an assertion about prime windows or the original shtuka filtration. Its relation to the [one-center Hasse budget](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) is structural: observe a quotient without recovering the full input, and test the distance only between inputs that change the designated output.

## Replay
```js
console.log(((Nmax)=>{
let checks=0;
for(let N=3;N<=Nmax;N+=2)for(let s=2;s<N;s+=2){
 const E=[];for(let v=0;v<N;v++)for(let w=v+1;w<N;w++)E.push([v,w]);
 const pop=(u)=>{let r=0;for(;u;u&=u-1)r++;return r};
 const C=[];
 for(let S=0;S<1<<N;S++)if(pop(S)%2===0&&pop(S&((1<<s)-1))%2===1)
 C.push(E.reduce((a,[v,w],i)=>a|((((S>>v)^(S>>w))&1)<<i),0));
 const M=Array(N).fill(Infinity);
 for(let G=0;G<1<<E.length;G++){
 const e=pop(G),k=Math.min(...C.map(c=>pop(G&c)));
 for(let t=1;t<=k;t++)M[t]=Math.min(e,M[t]);
 }
 for(let k=1;k<N;k++){const a=k<s?Math.ceil(s*k/2):s*k-s*(s-1)/2;if(M[k]!==a)throw Error(JSON.stringify({N,s,k,got:M[k],a}));checks++;}
}
return checks;
})(5))
```
