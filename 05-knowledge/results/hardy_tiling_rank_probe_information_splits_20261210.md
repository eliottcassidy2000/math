# Exact information splits for the paired-tiling rank probes

**Status: PROVED.** The observer and fixed all-one seam are those of [the rank-probe reconstruction](hardy_paired_tiling_rank_probes_20261210.md). These distributions are for uniform **marked** first tiles. They do not presume that the unmarked metagraph is sampled uniformly.

A first tile is a strict upper triangular binary matrix U. The bit read by the lower probe at (j,i) is B_ij, where B=(I+U)^−1 and i<j. Write Δ(i,j) for all original chord addresses (a,b) with i≤a<b≤j.

## Which original coordinates suffice?

For any fixed set E of revealed original coordinates, the rank bit B_ij is determined by those coordinates for **every** tile if and only if Δ(i,j)⊆E. In particular the sharp nonadaptive worst-case set-size budget for that rank bit is binom(j−i+1,2). This does not assert the same lower bound for adaptive queries under a particular partial assignment.

Proof. The finite geometric series for (I+U)^−1 expresses B_ij as the polynomial over F₂ of all increasing i-to-j paths, one monomial per path. Every path lies in [i,j]. Conversely, every chord in Δ(i,j) is contained in an increasing path connecting i to j: use the chord and join its two ends straight to i and j, omitting zero-length joins. The monomials are distinct squarefree products, and the multilinear representation of a Boolean function is unique. Thus each coordinate of Δ(i,j) is essential. Revealing any set that omits it cannot settle the response at all possible inputs.

## Exact conditional prediction

Call E interval-closed if (i,j)∈E implies Δ(i,j)⊆E. Then the original bits U_E and inverse bits B_E determine each other. One direction is the preceding proof; the other applies the same theorem to B=I+V, since (I+V)^−1=I+U. For a uniform marked tile, the full inverse off-diagonal vector is uniform because inversion is bijective. Consequently conditioning on U_E pins precisely B_E while all the other B bits remain independent and fair. If E is the initial m×m triangle, this is an exact prefix split at any m, not an asymptotic independence result. For a non-closed E, not every B_E bit is determined uniformly over inputs.

This parallels [the angular prefix split](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941394990879), but here the retained coordinates are controlled by interval containment and there is no approximation error. The first missing subinterval is a rigorous obstruction, in the limited sense of the seminar’s [stopped Farey search](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941394246549); it is not a Farey computation of the probes. The exact horizon likewise differs from the [fixed-depth Tate recovery horizon](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941407294209).

## Grouped probes

Even without retaining the probe addresses individually, fix any partition into groups G. Reports c_G counting rank losses in G come from exactly ∏_G binom(|G|,c_G) distinct marked first tiles, since each inverse bit-vector is possible exactly once. Under the uniform marked measure these counts are independent binomial variables, including if the grouping uses the isomorphism classes of the one-chord probe tiles. Under conditioning on interval-closed E, the contribution from known positions is a fixed offset and the remaining trials in each group stay fair. A group’s random dispersion is therefore controlled by how many unknown positions it contains, not by the complexity of its increasing paths. Passing to *uniform unmarked nodes* changes the sampling weights and is not covered.

## Replay

Run with Node.js. Expected `{ boards: 33866, dependencies: 371 }`. It exhausts all first tiles from orders 2 through 6 and tests each proposed sensitivity by toggling that original coordinate.

```js
function inverse(z,n,pairs){
 const U=Array(n).fill(0), B=Array.from({length:n},(_,i)=>1<<i);
 pairs.forEach(([i,j],k)=>{if(z&(1<<k))U[i]|=1<<j;});
 for(let i=n-1;i>=0;i--)for(let j=i+1;j<n;j++)if(U[i]&(1<<j))B[i]^=B[j];
 return B;
}
let boards=0, dependencies=0;
for(let n=2;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const N=2**pairs.length, table=[];
 for(let z=0;z<N;z++){table.push(inverse(z,n,pairs));boards++;}
 pairs.forEach(([a,b],k)=>{
   const dif=Array(n).fill(0);
   for(let z=0;z<N;z++)if(!(z&(1<<k)))
     for(let i=0;i<n;i++)dif[i]|=table[z][i]^table[z^(1<<k)][i];
   for(const [i,j] of pairs){
     const actual=Boolean(dif[i]&(1<<j));
     if(actual!==(i<=a&&b<=j))throw Error([n,a,b,i,j]);
     dependencies++;
   }
 });
}
console.log({boards,dependencies});
```
