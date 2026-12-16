# Exact round law for disjoint sunflower petals, with two located erasures

There are m≥2 rivals of the all-zero center. Rival i has ones precisely on petal i; the petals are disjoint and each contains at least D=2t+3 flags. We must distinguish center from any rival (not identify the rival), with t≥0 wrong binary replies, two located missing replies, and no rereads. The [three-petal one-lie example](https://github.com/eliottcassidy2000/math/blob/c6f6a64bb1d33220a6264dd26953067284f6bd99/research/sunflower-two-round-optimality-and-first-erasure-gap.md) is the smallest instance of a uniform exact law:

| Batches allowed | Exact worst-case reads |
|---|---:|
| One | m(2t+3) |
| Two | m(t+1)+t+2+min(t,m−1) |
| Three or more | m(t+1)+t+2 |

Thus when at least one lie is allowed, exactly three batches are necessary to attain the full-feedback optimum. The two-batch penalty is the smaller of the lie budget and the number of other petals. There is a switch at m=t+1: on the many-petal side it is best to open with t+1 in each; on the few-petal side t+2 in each suffices. This is a readout game, not a prime-occurrence claim.

## Pair accounting after the first batch

Let bᵢ be first reads on petal i; write w and q for all first-batch ones and erasures, with wᵢ,qᵢ the counts on i. If the center is still possible and rival i survives, the sum of their first-batch discrepancies is bᵢ−qᵢ+2(w−wᵢ). Thus a final fixed batch must include at least
```
D − bᵢ − (q − qᵢ) − 2(w − wᵢ)
```
fresh flags on petal i. These demands add over surviving rivals, since the petals are disjoint. This is exact by disjointness of two Hamming balls with the remaining lie allowances, after up to 2−q further erasures. If the center has already been ruled out, no extra readings are needed.

## Two-batch lower bound: four opening cases

Put B=Σbᵢ. Call bᵢ≤t low, and bᵢ=t+1 weak.

1. **No lows and at least two weak petals.** Send all zeros with one erasure in each of two weak petals. Both survive and each demands t+1 fresh reads. Total ≥(m+2)(t+1).
2. **No lows and at most one weak petal.** Select a petal of minimum size b. The adversary can confine all discrepancies and erasures to it and keep both center and that rival alive when b<D: use at most two erasures and balance the nonerased disagreements between their budgets. The fresh demand there is D−b. If b≥D the lower bound B+D−b follows from B alone. In either case the other m−1 petals each start with at least t+2, so the total is ≥D+(m−1)(t+2)=(m+1)(t+2)−1.
3. **There are lows and a weak petal.** Send zeros with exactly one erasure in the weak petal. All L≥1 lows survive and demand D−bᵢ−1 apiece; the weak petal demands t+2. Counting the opening gives total ≥(m−L)(t+1)+L(D−1)+(t+2)>(m+2)(t+1).
4. **There are lows and no weak petal.** Send all zeros without erasure. Each low demands D−bᵢ, and every other bᵢ≥t+2. Total ≥LD+(m−L)(t+2)≥(m+1)(t+2)−1.

Together the lower bound is the minimum of the two claimed openings.

## Attainment and the third batch

Open with b=t+1 everywhere. A surviving rival satisfies 2wᵢ+qᵢ≥w+1, so there are at most two. The two-batch completion costs at most 2(t+1) extra: with one survivor the demand is at most t+2, and with two survivors both behave at equality, all erasures are spent, and each needs at most t+1. Alternatively open with b=t+2 everywhere. Now two survivors would need 2w+4 in total, but have at most 2w+2; one survivor requires at most t+1 more. These meet the two bounds.

For three batches use b=t+1. If two rivals remain, both have spent all their lies, both erasures have been spent, and the center has d≤t lies left. Query one fresh flag in the first survivor’s petal. A zero removes that rival and leaves at most d+1 checks on the second petal. A one removes the other rival and spends one center lie, leaving at most d more checks in the same petal. This adds at most t+2 reads after the opening. It matches the [unrestricted feedback lower bound](https://github.com/eliottcassidy2000/math/blob/600765b3a7491185886aa96c5985c798fe52f59f/research/weil-centered-sunflower-false-flags-and-located-erasures.md) with zero shared flags. One fixed batch needs D flags from every petal by pair distance.

The optional replay independently exhausts sorted openings of small disjoint banks with D flags per petal. The proof needs only the lower bound on available stock and does not use the replay.

```js
function two(m,t,e){
const D=2*t+e+1,b=[],out={best:Infinity,configs:[]};
function assess(k){
 if(k>=out.best)return;
 let wmax=0;const el=[],ol=[];
 // State branch over total observed ones and erasures. Center only survives for w<=t.
 for(let w=0;w<=t;w++)for(let q=0;q<=e;q++){
 const memo=new Map();
 function f(i,l,r){
  if(i===m)return l||r?-Infinity:0;
  const key=[i,l,r].join();if(memo.has(key))return memo.get(key);
  let x=-Infinity;
  for(let z=0;z<=Math.min(r,b[i]);z++)for(let a=0;a<=Math.min(l,b[i]-z);a++){
    const d=w+b[i]-2*a-z,need=d<=t?D-b[i]-(q-z)-2*(w-a):0;
    x=Math.max(x,need+f(i+1,l-a,r-z));
  }
  memo.set(key,x);return x;
 }
 wmax=Math.max(wmax,f(0,w,q));if(k+wmax>out.best)return;
 }
 if(k+wmax<out.best){out.best=k+wmax;out.configs=[];}out.configs.push(b.slice());
}
function go(i,j,Z){if(i===m){assess(Z);return;}for(let k=j;k<=D;k++){if(Z+k*(m-i)>out.best)break;b.push(k);go(i+1,k,Z+k);b.pop();}}
go(0,0,0);return out;
}
for(let t=0;t<=4;t++)for(let m=2;m<=8;m++){
 const D=2*t+3,expected=Math.min((m+2)*(t+1),(m+1)*(t+2)-1);
 if(two(m,t,2).best!==expected||expected!==m*(t+1)+t+2+Math.min(t,m-1))throw Error('two-round law');
}

```
