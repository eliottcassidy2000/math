# Distinct figurate sums at every prescribed target above five exact cutoffs

Recent [three-slot angular](https://github.com/eliottcassidy2000/math/blob/66084d4f71fcc883ad01a0ead6b2772b02ec3017/research/littlewood-pollock-growing-angular-three-slot-ladder.md) and [four-slot circular](https://github.com/eliottcassidy2000/math/blob/5d6c16f2733d89a4bb604b97a14d3652a4e61bfc/research/pollock-rational-circle-four-slot-banks-sublogarithmic-coverage.md) banks construct long intervals with fixed-moment and dilation controls. If those controls are dropped and the aim is a **prescribed integer**, there is a simpler route: reserve a distinct finite tail and use offset greedy only on strictly larger indices. It is a distinct-index completion of the [archived greedy shrinkage](https://github.com/eliottcassidy2000/math/blob/c3ccdb4c99c1c514137dbba8faa06d6e250a36ff/05-knowledge/results/riemann_pollock_greedy_stopping_entrance_law_20261210.md), not a claim of novelty for greedy stopping or for polynomial completeness. The [D'Angelo machinery](https://sites.math.rutgers.edu/~zeilberg/mamarimPDF/jpda.pdf) is related to finite certificates for completeness.

For each polynomial in the table, the greatest integer not a sum of distinct positive values is A−1 (no restriction on the number of terms). The interval [A,B] has an explicit subset certificate on indices 1 through H. K is the smallest uniform term budget for that **named tail** under that cap.

| Family | Last missing | H | A | B | K | Tail witness requiring K |
|---|---:|---:|---:|---:|---:|---:|
| Tetrahedral | 558 | 13 | 559 | 1118 | 8 | 1077 |
| Octahedral | 3255 | 16 | 3256 | 6536 | 9 | 3273 |
| Cubes | 12758 | 20 | 12759 | 22019 | 10 | 13037 |
| Icosahedral | 22702 | 21 | 22703 | 48134 | 10 | 22920 |
| Dodecahedral | 63164 | 21 | 63165 | 108924 | 13 | 64143 |

Every prescribed N≥A can be represented using distinct values in at most
```
log(log N)/log(3/2) + O(1)
```
terms for each family. If the leading coefficient of its defining cubic f is a>0, the construction has asymptotically optimal **total index**, `(N/a)^(1/3)+O(N^(2/9))`. It does not preserve the first two moments of the chosen indices; thus it does not replace the marked-interval ladders in tasks that require them. It also does not settle any fixed-term Pollock conjecture.

## Greedy completion without repeats

B−A+1=f(H+1) exactly. If N>B, choose the largest n with f(n)≤N−A. Then n>H and the new residual r=N−f(n) lies in [A,A+f(n+1)−f(n)−1]. If another greedy step is needed, its index is strictly below n because f(n+1)−f(n)<f(n) for all n>H. For each certificate this strict inequality follows from the nonnegative forward differences through order three of the cubic `2f(n)−f(n+1)` at H+1, checked below. The process terminates in [A,B] and that tail uses only indices ≤H. Thus neither a greedy index nor a tail index is repeated.

The residual is O(N^(2/3)), yielding the upper term count by iterating on log N. The leading greedy index is `(N/a)^(1/3)+O(1)` and the next index is O(N^(2/9)); after that the descending indices shrink by a factor at least two above a fixed cap, so their total is O(N^(2/9)). Conversely, any set of indices with total U produces at most `a U³+O(U²)`, by bounding the sums of their cubes and squares by the cube and square of their sum. This proves the leading-factor optimality for total index, not for the number of terms.

To check that the preceding integer A−1 is unrepresentable, test all indices j with f(j)≤A−1, not merely those in the terminal cap. This matters for cubes and dodecahedra.

## Exact first-failure thresholds for this prescribed algorithm

Let x=N−A and let d_k be the smallest nonnegative x requiring more than k **large greedy moves** before entering the named tail. Then d_0=f(H+1), and
```
d_(k+1) = f(n) + d_k,
n = smallest integer >= H+1 with f(n+1)−f(n) > d_k.
```
In a greedy cell starting at f(n), remainders cover exactly the integer prefix below the next gap. The first cell that can expose the least failing remainder d_k gives the formula, without any probabilistic assumption. The first five thresholds are:
```
Tetrahedral: 560, 6544, 253449, 60410685, 221410094101
Octahedral: 3281, 49242, 2629223, 1008631954, 7551304291435
Cubes: 9261, 184877, 15437869, 11681630701, 242993987097902
Icosahedral: 25432, 530236, 47406352, 39754040236, 964796140343291
Dodecahedral: 45760, 954360, 85331156, 71557270136, 1736633052557391
```
Since f(n+1)−f(n)∼3a n², this recurrence implies `d_(k+1)∼d_k^(3/2)/(3^(3/2) sqrt(a))`. Thus the logarithmic coefficient in the worst-case bound is sharp for **this greedy algorithm**, not necessarily for shortest representations.

## Bitset replay

```js
const rows=[
 [n=>n*(n+1)*(n+2)/6,13,559,8,1077],
 [n=>n*(2*n*n+1)/3,16,3256,9,3273],
 [n=>n**3,20,12759,10,13037],
 [n=>n*(5*n*n-5*n+2)/2,21,22703,10,22920],
 [n=>n*(9*n*n-9*n+2)/2,21,63165,13,64143]
];
const present=(x,n)=>!!((x>>BigInt(n))&1n);
for(const [f,H,A,K,w] of rows){
 const L=f(H+1),mask=(1n<<BigInt(L))-1n;
 const M=Array(K+1).fill(0n);M[0]=1n;
 for(let j=1;j<=H;j++)for(let k=K;k>=1;k--)M[k]|=M[k-1]<<BigInt(f(j));
 const fewer=M.slice(0,K).reduce((x,y)=>x|y,0n);
 if(((fewer|M[K])>>BigInt(A)&mask)!==mask||present(fewer,w)||!present(M[K],w))throw Error("terminal");
 let all=1n;
 for(let j=1;f(j)<A;j++)all|=all<<BigInt(f(j));
 if(present(all,A-1))throw Error("last miss");
 let D=Array.from({length:4},(_,j)=>2*f(H+1+j)-f(H+2+j));
 while(D.length){if(D[0]<=0)throw Error("forward differences");D=D.slice(1).map((v,i)=>v-D[i]);}
}
```

Brady's [seven-octahedral asymptotic theorem](https://doi.org/10.1112/jlms/jdv061) and the [icosahedral/dodecahedral Pollock theorem](https://doi.org/10.1093/imrn/rnaf180) concern constant term bounds in different settings. The exact results here concern **distinct** values, an optimal terminal budget for a specified small cap, and a logarithmically growing greedy budget on a prescribed target.
