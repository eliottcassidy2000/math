# Full cap-three safe-word count and positive random-wall density

Let S_n count all length-n rows with entries in {0,1,2,3} whose leftmost entries under repeated absolute differences never exceed one. There is **no** restriction on the initial parity tape or on a chosen fold depth. In the iid uniform model the probability of an infinite safe left wall is between **0.207214174486565488 and 0.207214174486565490**. The finite-prefix probabilities approach it from above with error Θ(n·2^−n). This is a synthetic probability, not an assertion about prime gaps.

## Exact enumeration without a parity census

Use the [first-even-fold wall theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3d91b2923292b9f7acb075e228697e63c05843/abstract-concepts/gilbreath-cap-three-all-depth-extreme-run-theorem.md). Write k for the first all-even fold in the parity array, allowing the empty fold. Except for the all-zero safe word (k=0), depth k−1 must have odd parity at every surviving site. The first k−1 base parities are free; each later parity has a unique value by the leading coefficient of the Pascal row. For any such parity tape, the only suffix test after the left boundary is fixed is forbidding k consecutive extremes (0 or 3): the k-window apex must equal 1. This extends the [arbitrary-depth middle-register recurrence](https://github.com/eliottcassidy2000/math/blob/297fbdfcfaf6c9cfd94dd77bbdd1f4e2c2c17e6f/research/gilbreath-cap-three-alternating-layers-all-depth-middle-register.md) by summing all layers, including newly born layers.

At length k−1 take **all** safe prefixes, with multiplicity classified by their trailing run of extremes. To create layer k, choose the forced parity for the new final symbol to give odd apex and extend the cutoff-k trailing-run register by one step. The only other choice is extreme versus interior, except that completing the forbidden run is disallowed. All earlier left boundary entries are safe because they lie in the old prefix. Thereafter this layer evolves with the same register. There is no overlap between layers because an odd row at depth k−1 precludes any earlier all-even parity row. The all-zero word is tracked separately, even when the prefix is empty.

Let B_n be the sum over nonzero layers k of the number of safe length-n words in that layer with exactly k−1 trailing extremes. For n≥1,
```
S_(n+1) = 4 S_n − 2 − B_n.
```
Existing nonzero layers offer twice their old mass minus B_n; the new layer offers twice S_n minus one, because only the all-zero old word has a full extreme tail. Add the new all-zero word. This gives 1,2,5,16,58,222,869,3438,13672,54518,... starting at length zero. The full transfer below takes O(N³) elementary integer additions to reach length N, with O(N²) working integers.

## Tail and its order

For each k≤n there are 2^(k−1) ways to set the parity tape, and a tail of exactly k−1 extremes fixes k mark positions (the last k−1 plus their preceding interior). Hence B_n≤n·2^(n−1). Safety events decrease with length, and the recurrence gives
```
0 ≤ S_n/4^n − P(infinite safe wall) ≤ (2/3)·4^(−n)+(n+1)·2^(−n−2).
```
At n=64 this and the exact count in the replay give the bracket above, in particular a positive limit.

For sharp order, choose k between n/4 and n/3. Independently sample the first k−1 base symbols uniformly and all other still-free marks fairly; force an interior at position n−k+1 (one-based) and extremes after it. Set the remaining parity bits by the layer-k constraint. There are exactly 2^(n−1) such descriptions per k. The initial prefix is safe with probability at least the positive limit. The chance of any forbidden extreme run before the forced interior separator is at most n·2^−k by the union bound, before screening on prefix safety. No forbidden run can cross the separator or occur after it (that tail has length k−1). Thus for a positive fraction of these descriptions the words are safe. The chosen layers are disjoint, and there are linearly many of them, so B_n is bounded below by a positive constant times n·2^n for sufficiently large n. Substitution in the first-step density drop already proves the lower bound on the full tail. This argument does not assume the random parity tape reaches a fixed finite layer forever; the layers are a finite-prefix bookkeeping device.

## Replay

```js
function counts(N){
 let layers=[], S=[1n], seq=[1n], B=[];
 for(let n=1;n<=N;n++){
  const z=layers.reduce((s,v)=>s+v.at(-1),0n);
  B.push(z);
  const T=(v,k)=>Array.from({length:k},(_,j)=>j===0?v.reduce((s,x)=>s+x,0n):v[j-1]??0n);
  layers=layers.map((v,k)=>T(v,k+1)).concat([T(S,n)]);
  S=Array(n+1).fill(0n);S[n]=1n;
  for(const l of layers)l.forEach((x,j)=>S[j]+=x);
  const total=S.reduce((s,x)=>s+x,0n);
  if(n>1&&total!==4n*seq.at(-1)-2n-z)throw Error("recurrence");
  seq.push(total);
 }
 return {seq,B};
}
function brute(n){
 let s=0n;for(let c=0;c<4**n;c++){
  let a=Array.from({length:n},(_,i)=>c>>(2*i)&3), good=true;
  while(a.length){if(a[0]>1){good=false;break}a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
  if(good)s++;
 }
 return s;
}
const {seq,B}=counts(64);
for(let i=1;i<=9;i++)if(seq[i]!==brute(i))throw Error("brute");
if(seq.some((x,n)=>n>0&&B[n-1]>BigInt(n-1)*2n**BigInt(n-1)))throw Error("tail bound");

const d=4n**64n, w=10n**18n;
if(seq[64]!==70511329753856843537240454665796292072n)throw Error("64-count");
const upper=3n*seq[64], lower=upper-2n-3n*65n*2n**62n, den=3n*d;
if(lower*w<=207214174486565488n*den||upper*w>=207214174486565490n*den)throw Error("decimal bracket");

```

## Sharp leading coefficient

Write δ for the infinite safe-wall probability, and B_(n,k) for the term of B_n from layer k. Set q=n−k+1, the location of the last interior. The exact description space of size 2^(n−1) chooses the first k−1 parity bits freely and chooses all marks freely except for the interior at q and the k−1 extremes after q. All later parity bits are forced. Let m=min(k−1,q−1). Its first m symbols are iid uniform on {0,1,2,3}, so their probability of being safe is S_m/4^m.

Two further tests are needed for these descriptions. First, the wall must stay safe through length k−1. If q≥k it already does, conditional on passing length m. Otherwise, at a length ℓ from q to k−1, symbols have the law of iid uniform symbols conditioned on the specified marks from q through ℓ. This raises the probability of a **first** failure at length ℓ by at most 2^(ℓ−q+1). The preceding recurrence and upper bound on B show that, without conditioning, this first-failure probability is O(ℓ 2^−ℓ). Summing the conditional bounds costs O(n² 2^−q). Second, the no-k-extremes rule can only fail before q, since q is interior and the final run is exactly k−1. Free earlier marks give a union bound n·2^−k (and zero if q≤k).

It follows that B_(n,k)/2^(n−1) is δ+O(n² 2^−min(k,q)). For the O(log n) layers with min(k,q)≤4 log₂n, just use the bound [0,1]; on the rest the preceding error is uniformly O(n^−2). Hence
```
B_n = 2^(n−1) · (δ n + O(log(n+1))),
S_n/4^n = δ + (δ/4) n 2^−n + O(2^−n log(n+1)).
```
The coefficient δ/4 is therefore sharp, approximately **0.05180354362164137**. The method is a conditioning comparison for synthetic finite layers; there is no assertion of independence after conditioning on primality. The tail estimate in the earlier section is a nonasymptotic bracket, whereas this refinement identifies its leading constant.
