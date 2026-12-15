# Exact raw Pascal masking for two versus many exclusive bits

Assume the dyadic duration divides the suffix width. Reduce a two-flip difference by the [common-bit factorization](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md). Suppose the two reduced addresses have disjoint exclusive bit sets of sizes $a,b\ge1$; write $R=2^a,C=2^b$. The raw trace bases are $E$ (monomials) and $F=J(E)$ (superset Pascal). The [single-exception theorem](https://github.com/eliottcassidy2000/math/blob/eb29054c4a9031fc6ea5b567e30620554c34d3b1/research/gilbreath-pascal-mask-incomparable-single-exception.md) handles $a=1$.

For $a=2$ the exact nondominated budgets (incoming, terminal) are:
- $b=2$: $(6,0),(4,3),(3,4),(0,6)$, with a non-enumerative lower bound.
- $b\ge3$: $(C+2,0),(4,4),(0,C+2)$.

More generally, $x$ edits on one boundary cannot improve the opposite boundary's pure cost if $x<R$ and $x\le\log_2 C$, or if $x<C$ and $x\le\log_2 R$. This prices raw trace errors, not composed charge or prime realizability.

## Pair the corner column with a nonzero column

In the $F$ basis arrange the target as an $R$-by-$C$ binary-addressed grid. It is the two coordinate axes with the origin removed. The pure cost is $R+C-2$ at either boundary, since $J$ exchanges the two target summands. An incoming edit toggles a product of two principal superset filters.

At a nonzero column the target is the singleton row vector $e_0$. Canceling it requires all $R$ superset-Pascal row generators (the expansion of $e_0$ has coefficient one in each). So if $x<R$, **no nonzero column** can decrease cost. If column zero decreases cost, at least one of the incoming edits has column index zero. Let $g$ be the total vector toggled by those zero-index edits. From each of the at most $x-1$ remaining nonzero column indices, choose one set digit and require it to be zero in a test column. This excludes every remaining filter. If $x\le\log_2 C$, at least one column digit stays free, so the test column can be nonzero. At that column the toggle is precisely $g$. Its old vector $e_0$ is the complement of the old vector at column zero. Changing complementary vectors by the same $g$ changes their Hamming weights by opposite amounts, so the test column pays the whole corner saving. Nothing else can save a bit. Swap digit blocks or swap the bases for the other versions.

## An open row and an open column cannot coexist

In the mixed basis $E$ on the row digits and $F$ on the column digits, the target is all ones except the origin. In this basis an incoming edit touches one row via a column superset filter; a terminal edit touches one column via a row superset filter. This is the two-address variant of the [one-flip rectangle](https://github.com/eliottcassidy2000/math/blob/ae808ea03e36f8e5982c02d1edd022d157fd24f5/research/gilbreath-arbitrary-boundary-traces-and-exact-carry-masking.md).

If there are fewer than $R$ incoming and $C$ terminal edits, the untouched row and column must be exactly row zero and column zero: their intersection is the only zero. Then every nonzero row and column has exactly one edit. To supply the border cells, each filter must contain index zero, so every filter is the full row or column. Every interior cell would be toggled twice, a contradiction. Therefore each valid mask has at least $R$ incoming or at least $C$ terminal edits.

For $R=C=4$, the first argument requires at least three edits at either boundary for a strict improvement, and the second forbids $(3,3)$. The [matched-singleton witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797360511082929) and its swap attain $(3,4)$ and $(4,3)$: with row digits in the low positions, incoming addresses $0,5,10$ leave terminal addresses $0,6,9,15$. For $R=4,C\ge8$, the column argument applies to $x\le3$ and therefore requires at least four edits at both boundaries. Assigning one whole target summand to each gives $(4,4)$. These lower and upper bounds give the full frontiers.

The [Petersen physical-edge lift](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md), [Zeckendorf return quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/zeckendorf-shear-return-quotient-and-metric-height.md), and [named Pascal observation faults](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/concepts/exact-vs-noisy-traces/sparse-pascal-adaptive-lies-and-erasures.md) all distinguish physical moves from transformed data. Here that distinction is exactly which row or column can be touched by one mistake.

## Replay (JavaScript)

```js
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n;};
let checked=0;
for(const [R,C] of [[4,4],[4,8],[4,16],[4,32],[8,8],[8,16]]) {
 const N=R*C,J=Array(N).fill(0n);let t=0n;
 for(let s=0;s<N;s++){
  if((s>=1&&s<R)||(s>=R&&s%R===0))t|=1n<<BigInt(s);
  for(let j=0;j<N;j++)if((s&j)===s)J[s]|=1n<<BigInt(j);
 }
 const cost=[pop(t),Infinity,Infinity,Infinity];
 function walk(i,d,y){if(d){cost[d]=Math.min(cost[d],pop(y));checked++;}if(d<3)for(let j=i;j<N;j++)walk(j+1,d+1,y^J[j]);}
 walk(0,0,t);
 if(R===4&&C===4) {
  if(cost[1]!==7||cost[2]!==6||cost[3]!==4)throw Error(String(cost));
  if((t^J[0]^J[5]^J[10])!==[0,6,9,15].reduce((s,j)=>s|1n<<BigInt(j),0n))throw Error("witness");
 } else if(cost.slice(1).some(x=>x<cost[0]))throw Error([R,C,cost].join());
}
console.log(checked);
```
