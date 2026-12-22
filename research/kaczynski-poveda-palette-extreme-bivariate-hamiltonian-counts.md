# Bivariate extreme palette spectrum: actual Hamiltonian counts and one finite exception
2026-12-22. Combine [the maximum palette theorem](https://github.com/eliottcassidy2000/math/commit/6e4deeba916ad780961b573efb2f9404bb534b2d), [classified runner-up](https://github.com/eliottcassidy2000/math/commit/2fffa87750351eb945216e671c2fbf3aa3a008fa), [classified third place](https://github.com/eliottcassidy2000/math/commit/0659bfaf056def65e6e64d279d9d6246bdad82), and [Q's book Hamiltonian path identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797965258655569).

For strong n-vertex tournaments with the three largest two-palette counts at n≥8, their Hamiltonian path counts are now completely determined:
```
two-palette level       F                    H
maximum                 2^(n−2)+1           2^(n−2)+1
runner-up               3·2^(n−4)+2         3·2^(n−4)+3
third                   3·2^(n−4)           3·2^(n−3)+3
```
The two runner-up converse classes share their H, and every one of the n−4 third-place book classes shares its H. The sole exceptional third-place board at n=7 has F=24,H=25, while the three book-position classes at n=7 have F=24,H=51. So the two-address spectrum is not monotone in Hamiltonian paths and the transition to the asymptotic bivariate rule occurs at n=8. This is not a formula for the full set of Hamiltonian counts.

## Maximum and third book
For a tournament A→b→c→A with b,c singleton, each Hamiltonian path either starts at c and ends at b, with H(A) choices, or uses b→c consecutively, with S⊆A before b and A\S after c. Thus H=H(A)+Σ_S H(A[S])H(A[A\S]), taking H(empty)=1. Ordered sums multiply both the H factor and this subset-split sum. Each singleton has H=1 and split sum=2. A directed triangle has H=3 and split sum=12 (two empty/full choices contributing 3 each, six other subsets contributing 1). This proves H=2^(n−2)+1 for a transitive A and H=3+3·2^(n−3) for A consisting of one directed triangle and n−5 singletons.

## Runner-up: path insertion and the single broken join
Use the lower-bound representative from the runner-up proof. The old book U has a transitive chain A of m=n−3 vertices, with last vertex a, and singleton anchors b,c. The added w beats only a, while every other old vertex beats w. Its only new triangle is w→a→b→w.

Every Hamiltonian path either ends at w, or has w immediately before a (w's unique out-neighbor). Ending at w extends any Hamiltonian path of U not ending at a, and there are H(U)−2^(m−1) such paths: in the book split formula a is last iff a is in the suffix after c, hence 2^(m−1) possibilities. If w immediately precedes a and the predecessor of w is absent or beats a in U, deleting w gives exactly one Hamiltonian path of U, and conversely insert w immediately before a in any old path. This supplies H(U) choices. The only bad join after removing w is b→a, since b is the only old vertex other than a not beating a. But in a path using b→w→a, a must be last (its only old outgoing arc is to b); the remaining prefix must be c followed by the earlier chain in order and then b. Exactly one such path. Consequently
  H(T)=2(2^m+1)−2^(m−1)+1=3·2^(m−1)+3.
Converse preserves Hamiltonian count by reversing paths, so both runner-up types share this value.

## Exact n=7 exception
For the canonical integer 38 representative from the third-place classification, construct the orientation matrix via lexicographic arc order (bit 1 iff lower vertex beats higher). The following path recursion gives H=25:
```js
let n=7,m=38,A=Array(n).fill(0),k=0;
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++,k++){
 if(m>>k&1)A[u]|=1<<v;else A[v]|=1<<u;
}
let D=Array.from({length:1<<n},()=>Array(n).fill(0));
for(let i=0;i<n;i++)D[1<<i][i]=1;
for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(s>>i&1)
 for(let j=0;j<n;j++)if((A[i]>>j&1)&&!(s>>j&1))D[s|1<<j][j]+=D[s][i];
console.log(D.at(-1).reduce((a,b)=>a+b)); // 25
```
The exception has the same palette count as the three order-seven chain-position types but fewer than half as many Hamiltonian paths. Thus the finite decoder count cannot be used as a monotone surrogate for Chan–Pak's Hamiltonian spectrum. The useful bridge is the actual two-mode path decomposition and the one bad join, not a scalar correlation.
