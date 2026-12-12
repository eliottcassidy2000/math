# Deterministic balanced fan construction at the sharp all-odd coefficient

For fixed e≥2 put t=floor(sqrt(2e/3)). A deterministic polynomial-time construction, as n grows through odd orders, gives a legal orientation-bit bank with t log₂ n+O_e(log log n) added fans correcting e arbitrary bad readings in the cyclic interval frame. It does not read any unknown arc while selecting the bank. This derandomizes the label injection in the independent [Weil all-order proof](https://github.com/eliottcassidy2000/math/blob/644cbaabe101c191841eb9a2385a7a0883abdf24/research/cyclic-fan-optimal-leading-count-all-odd-orders.md) and [Hardy's parallel proof](https://github.com/eliottcassidy2000/math/blob/f803903c9d10665f4db485532a8238bc88774b1e/05-knowledge/results/hardy_all_odd_dyadic_fan_sharp_leading_coefficient_20261212.md). The sharp coefficient itself was already obtained there; the contribution here is removing random choice from both code and labeling. No fast decoding or optimal additive term is asserted.

## Potential that can be evaluated during an injection

Keep the original field pool, odd-power labels and a systematic binary encoding of distance D=e−1+2t. All nonzero linear bits on the field blocks are within O_e(sqrt n) of balanced in the full field pool by the cited [additive character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). This includes pairwise XORs of distinct code bits.

For a raw coefficient column w and a family of fixed sets of old sites 𝒜, let
```
Z(w,𝒜)= Σ_(A∈𝒜) (−1)^(Σ_(i∈A) w_i).
```
Use these tests:
1. For each column, use all cyclic length-m windows, m=(n−1)/2. Then Z=n−2|Pw|, with P the window map.
2. For each column, use symmetric differences of the window at i and that at i+m. Then Z=2·(number of equal physical pairs)−n.
3. For each column and each XOR of two distinct columns, use all n singleton sets. This tracks coefficient weight and pairwise distance from equality or complementation.

Use Φ equal to the sum of the squares of all these Z. Under a uniform injection from old sites into the field pool, each individual column or column XOR is a uniform slice conditional on its weight. The chance of a weight departing by more than O(n^(2/3)) from half is O(n^−1/3) by hypergeometric variance. The [fixed-slice parity estimate](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md) therefore gives unconditional bias O_e(n^−1/3) on any nonempty proper queried set. Inside every test family above, A⊕B for distinct members is nonempty and proper: for windows, their sizes are m and 2m=n−1 bounds the symmetric difference; equal-pair tests omit exactly one site, so a difference of them has size two; for singleton tests it also has size two. Expand Z² using the parities on A⊕B. Its expectation is O_e(n^(5/3)) per family, hence EΦ=O_e(n^(5/3) log² n). This unconditioned objective needs no joint law for different code columns.

Choose port labels in a fixed order. For a given test column (including any XOR column), after any partial injection let U labels remain unused, with K ones in this column. If l positions in a query set remain unassigned and the already assigned parity is p, its conditional signed parity average is exactly
```
(−1)^p · [Σ_j (−1)^j binom(K,j)binom(U−K,l−j)] / binom(U,l).
```
Unassigned queried positions form a uniform l-subset of the remaining labels, even when the other unassigned positions will also be filled injectively. Expand each square and use this expression on the symmetric differences. Enumerate the remaining label for the next port and take the branch of smallest exact conditional Φ. It never increases. Thus every needed final statistic differs from its balanced value by O_e(n^(5/6) log n). All calculations here are polynomial for fixed e: the field pool has fewer than 2n elements and there are O_e(log² n) sets of n tests, so even an exhaustive sum of test pairs for each candidate remains polynomial. Counts are binomial integers; one may clear denominators using the common number of completions of a partial injection, which has O(n log n) bits.

## Finish the physical repair and the outer code

The final number of 00 and 11 physical pairs is n/4+O_e(n^(5/6) log n) for each column, by tests 1 and 2. Complement where necessary and apply the same disjoint two-tap balancing moves as before. Across all columns O_e(n^(5/6) log² n)=o(n) moves suffice, and their coordinate sites can be kept disjoint. Each old fingerprint therefore changes in at most one bit; each even mask on at most 2t ports retains at least D−2t=e−1 detecting coordinates. Test 3 guarantees that the columns, before their sublinear number of edits, were far from each other and from their complements and any coordinate unit. Thus the repaired physical fans are distinct and not old duplicates. The row-or-row-difference lemma and even cross weights finish the distance proof.

To choose the outer code deterministically, start with the identity and O_e(log k) random parity functionals. Count in an integer potential the systematic messages of weight <D which fail distance D, plus zero, duplicate and identity-colliding new rows. The usual binomial expectation is below one with a large enough fixed constant in O_e(log k). Enumerate the O_e(k^(D−1)) relevant nonzero messages. During conditional fixing of functional coefficients, each parity evaluation is fixed or fair, independently across remaining rows; collisions are products of elementary coordinate probabilities. Therefore conditional expectation finds a zero-violation code in polynomial time. An irreducible degree-k binary polynomial can likewise be found by finite enumeration and polynomial irreducibility tests (2^k=O(n)). No randomness remains in the bank construction.

## Exact check of the conditional-moment formula

The replay compares against literal injection completions for 3,072 tests (all raw bit columns on eight labels, four prefixes, three statistic families). This verifies the conditional moment calculation, not the asymptotic fan guarantee.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function C(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;}
function parityMoment(U,K,l){
 let W=0n;for(let j=0;j<=l;j++)W+=(j%2?-1n:1n)*C(K,j)*C(U-K,l-j);return [W,C(U,l)];
}
const N=8,n=5,m=2;
const windows=Array.from({length:n},(_,i)=>(1<<i)|(1<<((i+1)%n)));
const traces=[windows,windows.map((a,i)=>a^windows[(i+m)%n]),Array.from({length:n},(_,i)=>1<<i)];
let tests=0;
for(let raw=0;raw<(1<<N);raw++)for(const pre of [[],[2],[3,5],[7,2,0]]){
 const U=N-pre.length,K=pop(raw)-pre.filter(i=>raw>>i&1).length;
 const cnt=[0n,0n,0n];let total=0n;
 function visit(w,used){
  if(w.length===n){
   let z=0;for(let i=0;i<n;i++)if(raw>>w[i]&1)z|=1<<i;
   traces.forEach((s,i)=>{const f=s.reduce((a,b)=>a+(pop(b&z)%2?-1:1),0);cnt[i]+=BigInt(f*f);});
   total++;return;
  }
  for(let x=0;x<N;x++)if(!(used>>x&1))visit([...w,x],used|1<<x);
 }
 visit(pre,pre.reduce((a,i)=>a|1<<i,0));
 traces.forEach((s,i)=>{
  let v=0n;
  const den=Array.from({length:n-pre.length+1},(_,j)=>C(U,j)).reduce((a,b)=>a*b,1n);
  for(const a of s)for(const b of s){
   let x=a^b,p=0;for(let j=0;j<pre.length;j++)p^=((x>>j)&1)*((raw>>pre[j])&1);
   const [num,d]=parityMoment(U,K,pop(x>>pre.length));v+=(p?-1n:1n)*num*(den/d);
  }
  if(v*total!==cnt[i]*den)throw Error("moment mismatch");tests++;
 });
}
console.log(tests);
```
