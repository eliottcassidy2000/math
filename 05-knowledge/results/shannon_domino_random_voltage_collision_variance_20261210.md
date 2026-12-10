# Fourth-moment concentration for programmed domino voltages

This strengthens [Euler's average near-Haar programming bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796936407856179). It concerns independently programmed outward marks in a finite **abelian** voltage group. The exact collision variance is a four-state transfer; mixed orientations keep precisely the deck's two-torsion.

Let W legal words of length L on Q lanes be given, possibly with both exterior states pinned, and suppose any pair of adjacent internal states forbids equality after relabeling. Give each site/state an independent uniform mark in a finite abelian group G of size N; the word voltage Y_w is the sum of its marks. Let
```
C = number of ordered (u,v), u≠v, with Y_u=Y_v.
```
For two such ordered word pairs (u,v),(x,y), call them aligned if at every site both pairs are equal within themselves, or both unequal with the same unordered pair of states. At an unequal site the orientations can agree or disagree. Let A count the aligned ordered pairs of pairs with just one orientation used across all unequal sites, and B count those in which both orientations occur. Then
```
E C = W(W−1)/N
Var C = [(N−1)A + (|G[2]|−1)B]/N².
```
If not aligned, one of the two differences uses a random mark absent from the other, and conditioning on the other marks proves independence of the two zero tests. Every single nonempty difference is uniform. If consistently aligned, the differences are equal up to sign, so both vanish with probability 1/N. If mixed, write the differences D+E,D−E with D,E independent uniform in G, from the two nonempty sets of sites. Both vanish iff 2D=0 and E=−D, giving the torsion correction. This calculation includes repeated word pairs and shared words, without any extra terms.

## Why the correlations are negligible at the coding threshold

There are four local patterns for aligned pairs of pairs. They are all four states equal, or one of the three pairings of four positions into two equal-state blocks with two distinct labels. These latter states are the simultaneous-inactive pattern and the two orientations of activity. An aligned quadruple path can be counted by a transfer that remembers the pairing pattern and the two previous lane labels. For an unpinned bound, all coordinates are symmetric under lane relabeling; the exact four-pattern transition has first row
```
(Q−1, (Q−1)(Q−2), (Q−1)(Q−2), (Q−1)(Q−2)).
```
Each of the other three rows has first entry Q−2, diagonal entry Q²−3Q+3 and each off-diagonal entry among those three equal to (Q−2)(Q−3). This counts the choices of one or two new lane labels avoiding the old lane in all four positions. Pins can only remove paths. Thus A+B≤O_Q(λ_Q^L), with λ_3=5 (positive eigenvector (2,1,1,1)), and, for Q≥4, λ_Q=(Q−1)(3Q−5) by the maximum row sum. In either case λ_Q<(Q−1)^3.

Write μ for the empirical voltage law on all legal words. The Pearson discrepancy
```
D = N·sum_g (μ(g)−1/N)²
```
has mean (N−1)/W and variance O_Q(N λ_Q^L/W⁴), by expressing sum μ²=(W+C)/W². With both exterior states fixed, W is the corresponding entry of (J−I)^(L+1), so W is uniformly comparable to (Q−1)^L. With no pins it is Q(Q−1)^(L−1). Therefore at L=log_(Q−1)N+O(1), the discrepancy concentrates around its exact mean, with failure probability exponentially small in L for any fixed relative error. A union bound makes this simultaneous over all Q² pin pairs. In particular the near-Haar existence bound from the second moment is typical at that scale: TV≤(1/2)sqrt(D). This does not imply full support or concentration for arbitrary pre-existing physical marks; the programming can use the outward arc class from the [physical pinned weld](shannon_cayley_domino_outward_programming_weld_20261210.md).

## Exact replay

The direct means and variances over all programs in 24 small pinned scenarios agree with the aligned-pair formula (155,388 labelings).
```js
console.log((()=>{
let tested=0, programs=0;
for(const Q of [3,4])for(const N of [2,3,4])for(let L=1;L<=2;L++)for(const beta of [0,1]){
 const W=[];function scan(word){if(word.length===L){if(word.at(-1)!==beta)W.push(word);return}for(let x=0;x<Q;x++)if(x!==(word.at(-1)??0))scan([...word,x]);}scan([]);
 const D=[];for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++)if(i!==j)D.push([i,j]);
 let A=0,B=0;
 for(const [i,j] of D)for(const [k,l] of D){let type=0,ok=true;
  for(let h=0;h<L;h++){const [u,v,x,y]=[W[i][h],W[j][h],W[k][h],W[l][h]];if(u===v&&x===y)continue;
   if(u!==v&&u===x&&v===y){type|=1;continue}
   if(u!==v&&u===y&&v===x){type|=2;continue}
   ok=false;break;
  }
  if(ok)if(type===3)B++;else A++;
 }
 let S=0, SS=0,M=N**(Q*L);
 for(let k=0;k<M;k++){let m=k,a=[];for(let i=0;i<Q*L;i++){a.push(m%N);m=Math.floor(m/N)}
  const z=W.map(w=>w.reduce((s,y,h)=>s+a[h*Q+y],0)%N);let C=0;for(const [i,j] of D)if(z[i]===z[j])C++;
  S+=C;SS+=C*C;
 }
 if(S*N!==M*D.length||SS*N*N!==M*(D.length**2+(N-1)*A+((N%2===0?2:1)-1)*B))throw Error(JSON.stringify({Q,N,L,beta,A,B,S,SS}));
 tested++;programs+=M;
}
return {tested,programs};
})());
```
