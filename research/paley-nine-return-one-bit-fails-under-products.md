# One named partner bit loses information across repeated nine-clock returns

A single return has the same total variation from uniform whether you read the whole permutation or ask whether one named original pair survives. That fact is **not composable**: two independent returns already distinguish the experiments better if the whole return is retained. Three independent returns go further: **no binary first read**, even followed by complete access to both later returns, can retain all the testing distance.

## Return kernel

The nine-clock switch walk exchanges two pairs of a perfect matching on six marked positions. The six clean states are bijections between the two shores. The nine mixed states are encoded by their sole cross-pair, a cell of a 3×3 board. From one mixed state there are four mixed neighbors (the rook graph) and two clean neighbors. A clean permutation has three mixed neighbors, its three cross-cells. Write B for this clean-to-cell incidence matrix. From a clean state followed until first departure, each neighboring mixed cell is equally likely. The excursion length ℓ is the number of mixed states before the next clean state, with law (1/3)(2/3)^(ℓ−1).

Conditioned on a mixed step, the rook transition has eigenvalues 1 on constants, 1/4 on functions of either one coordinate of zero mean, and −1/2 on the tensor of two zero-mean coordinates. B annihilates the one-coordinate mean-zero functions since every clean matching uses each row and each column once. At ℓ=1 the return is the original matching with probability 1/2, each of its three transposition partners with probability 1/6, and never either 3-cycle. Hence for every ℓ≥1 the return law from the identity is
```
P_ℓ(σ) = [1 + (−1/2)^(ℓ−1) χ(σ)] / 6,
χ(identity)=2,  χ(transposition)=0,  χ(3-cycle)=−1.
```
The ordinary return law Q after dropping duration is therefore (6,4,4,4,3,3)/24 in that class order, by summing the geometric series. The named-pair event contains the identity and one transposition. Its signed discrepancy **uniform minus return** is −1/12. The fraction here is a Markov-resolvent output; it is not by itself a connection to ζ(−1).

## Why one bit stops being enough

Compare n independent draws from Q to n independent uniform draws on S₃ (equivalently independent relative-return increments with the start of each re-centered). The full likelihood ratios are 3/2 for identity, 1 for transpositions, and 3/4 for 3-cycles. A deterministic compression preserves total variation exactly when each report fiber has no likelihood ratios strictly on opposite sides of 1.

| independent returns | full permutations | one named-pair bit per return | best fixed binary read per return |
|---|---:|---:|---:|
| 1 | 1/12 | 1/12 | 1/12 |
| 2 | 19/144 | 5/48 | 19/144 |
| 3 | 143/864 | 101/864 | 271/1728 |

For n=2, the named report pattern (survives, does not survive) can be identity followed by a transposition (above 1), or a transposition followed by a 3-cycle (below 1). The identity-only bit does retain the entire n=2 gap: any product with an identity factor is above 1, and one without it is at most 1.

For n=3, any binary first report identifies two of the three likelihood levels. Whichever two are identified, the other two **fully observed** returns can make their products straddle 1:
- identity vs 3-cycle: two transpositions, multiplier 1;
- identity vs transposition: a cycle and a transposition, multiplier 3/4;
- transposition vs 3-cycle: an identity and a cycle, multiplier 9/8.

Thus even adaptive later queries cannot repair that binary first bottleneck. Keeping the number of original pairs that survive, which is 3,1 or 0, is sufficient at every sample size because it gives the likelihood level. Among protocols that can only ask individual named survival bits, worst-case three queries in a single return are needed to determine that ternary statistic: two negative answers still allow either no fixed pair or the unasked fixed pair.

This is a marked-return testing result, not a statement about a tournament Hamilton-path count. The [two-arc toothpick chart](https://github.com/eliottcassidy2000/math/blob/f66a8de87db1e070b6ac4e97c14546f2874fa982/research/tournament-two-arc-selector-toothpick-contact-code.md) illustrates why a sufficient bit for one comparison need not be a sufficient carrier for subsequent comparisons.

```js
const P=[6,4,4,4,3,3],U=[4,4,4,4,4,4];
function tv(A,B,k){let z=0;function rec(c,a,b){if(!c){z+=Math.abs(a-b);return;}for(let j=0;j<A.length;j++)rec(c-1,a*A[j],b*B[j]);}rec(k,1,1);return z;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b)=>[a/gcd(a,b),b/gcd(a,b)].join("/");
function push(A,B,m){let a=[0,0],b=[0,0];for(let i=0;i<6;i++){a[m>>i&1]+=A[i];b[m>>i&1]+=B[i];}return [a,b];}
for(let k=1;k<=3;k++){
 let best=-1,L=[];
 for(let m=0;m<64;m++){const [a,b]=push(P,U,m),q=tv(a,b,k);if(q>best){best=q;L=[m];}else if(q===best)L.push(m);}
 const named=push(P,U,3);
 console.log({k,full:frac(tv(P,U,k),2*24**k),named:frac(tv(...named,k),2*24**k),best:frac(best,2*24**k),masks:L});
}
```
