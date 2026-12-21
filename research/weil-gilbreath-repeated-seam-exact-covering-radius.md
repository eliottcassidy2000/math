# Balancing proves an exact covering-radius transfer to the folded Pascal seam

For distance j=M−c with M dyadic, put d=the smallest dyadic ≥c and h=min(c,s), where s is the source length. Write T=s+j. The unit covering radius here is the maximum, over all source syndromes, of the minimum Hamming weight of the physical report. This is an optimistic charge for the local restart model.

**Theorem.** If M≥2d, let ℓ_i be the length of physical residue path i mod M, ignoring empty paths. Set B=Σ_i floor(ℓ_i/2). On the d-position smaller seam, charge one for toggling a residue if all of its nonempty paths have odd length, zero if it has an even-length path, and infinity if it has no paths. Let R_* be the maximum minimum cost of the first h rows of the (d−c)-th difference on that d-word. Then the original radius is **exactly B+R_***.

## Why taking the worst source does not break the folding

Use the [folded weighted decoder](https://github.com/eliottcassidy2000/math/blob/cc149613790b6b8342e6391a2ee4f5b1abfee628/research/weil-gilbreath-near-dyadic-seam-alias-and-dual-decoder.md). If T≥M, each of the d phase residues has at least two nonempty physical paths. In any prescribed differentiated syndrome, path i has complementary report weights; write its cheaper weight as floor(ℓ_i/2)−ε_i. Its toggle penalty is (ℓ_i mod 2)+2ε_i. The baseline is therefore B−Σε_i. Choosing the cheapest parity on each path just translates the remaining h-bit syndrome.

For the translated target, choose a minimum-cost correction in the **balanced** folded table with weights (ℓ_i mod 2). Its balanced cost is ≤R_*. For each group this correction toggles, choose a balanced cheapest representative as follows. If there is an even path, take an even path of least ε; otherwise take any path of least ε. There is an issue when very few even paths are present: the selected path's additive penalty need not cost at most the whole group deficit if it is the sole even path. But one can then use a different path, since there are at least two. More precisely: if the sole even path has deficit e and the least odd deficit is f, the cheapest actual penalty is min(2e,1+2f). This is ≤e+f because either e≤f or the integers satisfy e≥f+1. If there are two or more eligible paths of the balanced cheapest parity, twice their least deficit is already bounded by their sum. Thus every toggled group costs at most its balanced price plus the sum of its deficits. Untoggled groups cost nothing. The full optimum is ≤B+R_*.

Conversely, choose every path balanced, which is possible independently by prescribing its differentiated edges from a balanced length-ℓ_i pattern. With those edges fixed, the first h source equations can still be chosen arbitrarily: the leading coefficient of the c-th difference reconstructs all subsequent source bits. This attains the worst folded target at cost B+R_*. If T<M no path has more than one site, the formula reduces directly to the folded unit table with some inactive groups, and no balancing argument is needed.

## Two consequences

1. If at least d consecutive residue paths are even, every folded toggle is free and the radius is just B. For T=Mℓ+r, 0≤r<M, the even paths form the prefix of length r if ℓ is odd, or the suffix of length M−r if ℓ is even. Thus at T≥M any excess is confined to a window of fewer than d positions on either side of an odd multiple of M (on the initial octave, the T<M case uses its own incomplete seam).
2. Suppose s≥c and c=d−g with g a power of two dividing d. After splitting mod g, each smaller seam is a first-difference chain. Its two feasible assignments are complements. If k_a is the number of paid coordinates in lane a, the worst least weight there is floor(k_a/2), so **R=B+Σ_a floor(k_a/2)**. At a full odd octave with c=d−1 this excess is d/2, not one as in the Mersenne family c=1. At c=15 and M=32, for instance, s=15 gives radius 8.

This extends the [scaled Mersenne radius](https://github.com/eliottcassidy2000/math/blob/9a4e3f018be7b22cef3855d9cbc8eb1289a84f7b/research/euclid-gilbreath-near-dyadic-distance-path-syndrome.md) on the repeated side. It does not say anything about how the actual anchored tape realizes these witness syndromes.

The [repeated-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-repeated-window-pair-covering-radius.md) predicts that equal report fibers can trade a mismatch against a constraint. Here the exact trade is the inequality min(2e,1+2f)≤e+f. This is also a two-option threshold like the [Gilbreath parity-rounded plateau ledger](https://github.com/eliottcassidy2000/math/blob/0da11409dae5f56371f8fdd311949cc4701dc12c/research/hadamard-gilbreath-parity-rounded-suffix-plateau-ledger.md); the integer gap of one is what makes it exact. The [Riesel one-sided guard repair](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md) similarly separates equality of signatures from the effect of adding a new option: here an even physical path turns the common signature into a free switch.

## Replay

693 window sizes exhaustively checked in syndrome space, d≤M/2, M≤64, s≤11. The replay also checks the first-difference formula whenever applicable.

```js

const bit=(n,k)=>k>=0&&k<=n&&(k&~n)===0;
function all(n,j,s,w){
 let f=new Float64Array(1<<s).fill(Infinity);f[0]=0;
 for(let i=0;i<n;i++){
 let a=0;for(let r=0;r<s;r++)if(bit(j,i-r))a|=1<<r;
 let v=f.slice();
 for(let k=0;k<f.length;k++)v[k]=Math.min(f[k],f[k^a]+w[i]);
 f=v;}
 return Math.max(...f);
}
function radius(M,c,s){
 let d=1;while(d<c)d*=2;
 const T=M-c+s,h=Math.min(s,c),w=Array(d).fill(Infinity);
 let B=0;
 for(let i=0;i<Math.min(M,T);i++){
 const l=Math.floor((T-1-i)/M)+1;
 B+=Math.floor(l/2);w[i%d]=Math.min(w[i%d],l%2);
 }
 return B+all(d,d-c,h,w);
}
let cases=0;
for(const M of [2,4,8,16,32,64])for(let c=1;c<=M/2;c++)for(let s=1;s<=11;s++){

 let T=M-c+s;
 let R=all(T,M-c,s,Array(T).fill(1));
 if(radius(M,c,s)!==R)throw Error([M,c,s,R,radius(M,c,s)]);
 if(s>=c && (c+(c&-c))===(2**Math.ceil(Math.log2(c)))){
  const g=c&-c,d=c+g;let k=Array(g).fill(d/g),B=0;const lengths=Array.from({length:M},(_,i)=>Math.floor((T-1-i)/M)+1);
  const even=new Set();for(let i=0;i<M;i++){B+=Math.floor(lengths[i]/2);if(lengths[i]%2===0)even.add(i%d);}
  for(let a of even)k[a%g]--;
  if(R!==B+k.reduce((a,b)=>a+Math.floor(b/2),0))throw Error("order one");
 }
 cases++;
}if(cases!==693)throw Error(cases);

```
