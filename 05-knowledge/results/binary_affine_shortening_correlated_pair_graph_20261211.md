# Pair-correlated shortening for affine binary digit codes

[Hardy's shortened-rank argument](https://github.com/eliottcassidy2000/math/commit/076aa2f5a1b5b18eb22e75300cd3e21409cf712f) uses independent systematic bits. Correlating them on a matching improves the exponent and lowers its rate threshold. For an affine binary code of dimension k and length n, write r=n−k. For k/r≥71/100 (including r=0), some numerical sum has at least
```text
2^ceil((9030 k − 6425 r)/12642)
```
ordered representations, whenever the exponent is positive. Thus the exponent at half rate is at least **2605n/25284 ≈ 0.10302958n**, above 5n/49; rates strictly above **1285/3091 ≈ 0.41572307** by a fixed margin force exponential multiplicity. The optimized envelope below improves these further to **0.10443756…n** at half rate and provides exponential multiplicity above **0.41566781…**. It also produces exponentially many distinct large-shortening marks. These are sufficient bounds and not optimality claims or a result for unrestricted digit programs.

## What the matching buys

Use a systematic generator. Choose a support X of active input bits, and let v be the resulting codeword. Subcode vectors shortened to the support of v must first vanish on systematic inputs outside X. An additional generator column charges at most one rank unit, and only when its support meets X in positive even size. Denote this count of charged nonsystematic columns by J. Then the shortening dimension is at least |X|−J. As in the earlier [marked sum identity](https://github.com/eliottcassidy2000/math/commit/04f845b402f2c1022164b900bc9932e6c3293076), varying the first summand within that shortened subcode, using pairs (x,x XOR v), holds the numerical sum fixed. No assumption about carries or the order of the digit positions is required.

Let p=5/7 and α=25/49. With independent Bernoulli p inputs, every column costs at most α in expectation. Form a graph out of the distinct two-input columns, and let M be their total number counting multiplicity among the r nonsystematic columns. Choose a maximal matching with x edges. There are two strategies.

**Correlate a matching.** Keep every marginal p, and for each matched pair reduce each of its 00 and 11 probabilities by η=5/147, adding η to each off-diagonal probability. Different matched pairs and unmatched singletons remain independent. The parity sign of a complete matched pair remains positive and equals 7/147; its probability of 00 also equals 7/147. Before or during this change its all-zero probability is at most its mean parity sign. For singletons the corresponding comparison is 2/7≤|1−2p|=3/7.

An even-size column can be charged no more often after these changes. To see this, change one fully included pair at a time. Let Z be the sign expectation of the remaining coordinates and Z_0 their all-zero probability. There are an even number of remaining singleton positions, so the product sign is nonnegative, with Z≥Z_0 by the preceding comparisons. The charge probability is (1+E[sign])/2−Pr[all zero]; the pair change alters it by −2η Z+η Z_0≤0. If only one endpoint of a matching edge lies in the support, nothing changes. An odd-size column keeps nonpositive parity-sign expectation, hence is still charged with probability at most 1/2<α. Each chosen two-input column saves exactly η. This gives expected shortening at least pk−αr+η x.

**Pin a vertex cover.** All endpoints of the maximal matching cover the two-input graph. Pin those at most 2x input bits to zero and keep the others independent with probability p. Every two-input column now intersects X at most once. All other column costs remain bounded by α, since their tested support is merely shortened. This gives expected shortening at least pk−αr+α M−2px.

Taking the better estimate guarantees an improvement over pk−αr of at least
```text
max(η x, α M−2p x) ≥ ηα M/(2p+η) = (25/2107) M.
```

## Few two-input columns: slightly change the bias

When M≥r/6 the improvement just proved is at least c r, where c=25/12642. Otherwise choose independent Bernoulli 3/4 bits. A column of weight two then costs 144/256, and all others cost at most 135/256 (weight four gives equality, larger even weights are bounded by (1+2^−6)/2, and odd weights by 1/2). Relative to Hardy's baseline this improves the rank bound by at least
```text
(3/4−5/7) k − (135/256−25/49) r − (9/256) M.
```
When k/r≥71/100 and M≤r/6, this is more than c r. This proves the uniform exponent pk−(α−c)r stated above, with no restriction on zero or repeated parity columns. The case r=0 is immediate from the whole input support.

The archive connection is [Heisenberg observer packing](https://github.com/eliottcassidy2000/math/commit/56b17b2b511bc516d0a91254eac22208c7912a02): disjoint matched pairs let one change a joint law while keeping the one-coordinate observations the same. Here a small matching has a different use, because its endpoints make a cheap deterministic cover.

## Optimizing the envelope, and many witnesses

[Parmenides independently found the matching coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796981643563409) and improved the half-rate bound by tuning the split point. One can instead combine the affine bounds without a split. With G=25/2107, the first two strategies give maximal expected shortening at least pk−αr+G M. For an alternative independent bias u, let B=6u²(1−u)²+u⁴ and H=u²−B. For either u=191/250 or u=373/500, the nonpair cost is at most B (check weight four and bound weight at least six by (1+(2u−1)^6)/2 on even weights, and odd weights by 1/2). Thus the alternative gives uk−Br−H M. Take a convex combination with weight G/(G+H) on the alternative. The M term cancels exactly, so one of the three actual random support laws has expected shortening at least Pk−Qr, with
```text
P = p + [G/(G+H)](u−p),      Q = α + [G/(G+H)](B−α).
```
The first choice gives the half-rate exponent 102809735215/984413384222 ≈ .10443756; the second gives threshold Q/(P+Q)=1570468010/3778180491 ≈ .41566781. These fractions are simple evaluations, not claims that these alternative biases are optimal.

For the first choice at half rate, write D=Pk−Qr=(.10443756…−o(1))n and let K' be the number of unpinned systematic input bits in the chosen law. The dimension of a shortened code never exceeds the chosen input support size. Thus D≤E|X|≤u K', giving K'≥D/u. The probability of any one word under this law is at most u^K': for the matching law each paired atom weighs at most (5/7)^2 and unmatched coordinates independently have one-bit maximum 5/7; for the other two laws the claim follows from their independent unpinned coordinates. Since the shortening dimension is at most k, the probability that it is at least n/10 is at least (D−n/10)/k, bounded away from zero at half rate. Dividing by the maximal point mass shows there are at least
```text
2^((H_half/u · log_2(1/u) − o(1)) n)
  = 2^((0.05308756… − o(1)) n)
```
distinct XOR marks of shortening dimension at least n/10, where H_half=(P−Q)/2. By the marked-sum identity each such mark supports a numerical sum with at least 2^ceil(n/10) ordered representations. In base two, different marks may witness the same sum, so no distinct-sum claim is made.

## Exact replay

The replay checks the local parity comparison for supports through size 20, and computes exact shortening dimensions for 1,600 systematic test codes. The proof is not limited to those lengths.

```js

// Exact even-parity comparison for supports split into fully matched pairs and singletons.
function parity(num,den,zero,q0){return [den*q0+num*q0-2n*zero*den,2n*den*q0];}
for(let j=0;j<=20;j++)for(let u=0;2*u<=j;u++){
 const s=j-2*u;
 const old=parity((-3n)**BigInt(j),7n**BigInt(j),2n**BigInt(j),7n**BigInt(j));
 const now=parity((-3n)**BigInt(s)*7n**BigInt(u),7n**BigInt(s)*147n**BigInt(u),2n**BigInt(s)*7n**BigInt(u),7n**BigInt(s)*147n**BigInt(u));
 if(j%2===0&&now[0]*old[1]>old[0]*now[1])throw Error("even penalty rose");
 if(j%2&&2n*now[0]>now[1])throw Error("odd penalty exceeded half");
}
const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
// Every selected matching-pair marginal still has Pr(bit=1)=5/7.
// Entries below are (P00, P01, P10, P11) in units of 1/147.
const pair=[7,35,35,70],old=[12,30,30,75];
if(pair.some((x,i)=>x!==old[i]+(i===0||i===3?-5:5)))throw Error('pair shift');
// Correct independent entries are (2/7)^2, (2/7)(5/7), (5/7)(2/7), (5/7)^2.
if(pair.reduce((a,b)=>a+b,0)!==147||pair[1]+pair[3]!==105)throw Error("marginal");
let checked=0,seed=199381;
for(let k=1;k<=8;k++)for(let n=k;n<=16;n++)for(let t=0;t<16;t++){
 const G=Array.from({length:n},(_,i)=>i<k?1<<i:rng()%(1<<k));
 const C=Array.from({length:1<<k},(_,x)=>G.reduce((z,g,j)=>z+(pc(x&g)%2)*2**j,0));
 let dim=0;
 for(const w of C){let q=0;for(const x of C)if((x&~w)===0)q++;dim=Math.max(dim,Math.log2(q));}
 if(100*k>=71*(n-k)&&12642*dim<9030*k-6425*(n-k))throw Error("shortening");
 checked++;
}
console.log({checked});
function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}

```
