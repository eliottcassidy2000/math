# Sparse Gilbreath wall probes: exact density jumps for raw and pair reads

Work in the cap-two parity-zero block, with time aligned by first possible arrival, n wall flags Y, and X the contact bits. As in the [all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md), X=F Y mod z^n over F_2, with F=(1+z)^r for fixed width r≥1. Put w=wt(F)=2^popcount(r). This is an exact read problem, not prime arithmetic. Read the [two/three-contact density](gilbreath_sparse_contact_two_three_probe_density_20261213.md) and [contact comparison spanning forests](hardy_gilbreath_batched_k4_comparison_contact_budget_20261213.md) for the two prior sides. The marked phase perspective is also in the older [square-edge clock](../05-knowledge/results/zenodo_square_20260925.md).

## Raw reads saturate immediately at k=w

Suppose at most k contacts occurred. On the all-zero transcript, if wall coordinate j is not read, a singleton flag Y=z^j is indistinguishable from zero and its contact count is exactly the number of binary submasks of r below n−j. Hence all those coordinates with this number ≤k are required. In particular for k≥w **every one of the n raw reads is necessary**, even adaptively, and sufficient. Below w, at least one coordinate can be omitted whenever n>r: omit coordinate zero, read everything else, and the only nonzero wall invisible to those reads would have w contacts. Thus the exact full-read threshold for n>r is w.

At width 9, an omitted wall flag is made by four launches at offsets 0,1,8,9 from it (discard launches outside the block). Four possible launches require all n wall reads, not just density 2/9. Combined with the prior proof this gives the sharp change between k=2 or 3, with n/8+O(1), and k=4, with n. With fixed linear read locations, localization of at most k contacts requires detection of all nonzero patterns of size at most 2k: partition the support of their difference into two parts of size at most k, and use linearity. So at width 9 even localization of two contacts requires all raw flags, whereas localization of one, with zero allowed, costs n/8+O(1).

## Pair comparisons: a sharp density staircase

Allow a query of two wall flags by XOR, including a known zero reference for an absolute read. For fixed r and k≥w, define d=1+floor(k/w)≥2. The optimal zero-vs-nonzero detection budget, including adaptive probes, satisfies
```
n − floor(n/d) ≤ q(n) ≤ (1−1/d)n + O_(r,k)(1).
```
The upper bound uses fixed probes. For fixed (nonadaptive) localization replace k by 2k, provided 2k≥w. At width 9 four through seven possible contacts have pair-comparison detection density 1/2; eight through eleven have density 2/3. This is about comparisons of real wall flags after alignment, not a promise that an arbitrarily chosen contact bank is itself sparse.

**Lower bound.** Along the zero transcript form the query graph, including the reference vertex. A component not linked to the reference can flip in its entirety without changing any answer. A component of size s≤d−1 induces at most sw≤k contacts, since multiplying its indicator by F adds s translates of a w-term mask; a nonzero indicator has nonzero inverse. Thus every unanchored component has at least d flags. Connecting a component of s flags costs at least s−1 queries; connecting s flags to the reference costs at least s. This gives the lower bound even on the adaptive zero branch.

**Upper bound: random block comparison and a constant repair.** Read the final r positions (or all positions if fewer), and at most d−1 further terminal positions to leave a contiguous first bank of N≡0 mod d flags. Partition that bank uniformly into d-subsets, reading a spanning tree of pair XORs on each. Invisible walls must be unions of entire blocks, with terminal flags zero. For an h-subset of the bank, h divisible by d, the probability of being a union is
```
p_h = binom(N/d,h/d) / binom(N,h).
```
It is symmetric in h and N−h, decreases towards the middle along allowable sizes, and for fixed h is O_d,h(N^(-(d−1)h/d)). The middle monotonicity follows by cancelling the endpoint terms in p_(h+d)/p_h: the ratio is the product of h+1,…,h+d−1 divided by the product of N−h−1,…,N−h−d+1 before the midpoint. For min(h,N−h)≥d(k+1), the total expected invisible nonzero contact patterns is O(N^k · N^(-(d−1)(k+1)))=O(1), since F is invertible in the truncated ring and the total number of k-sparse patterns is O(N^k).

For either end of the h range, put t=min(h,N−h), fixed and divisible by d. Run the following count on the small flag support, or on the small *complement* within the bank. Split it into clusters at gaps greater than r. Multiplication by F sends distinct clusters to disjoint supports and a singleton cluster has weight w. In the complement case the baseline all-bank flip is multiplied to
```
F(1+z+...+z^(N−1)) = (F/(1+z))(1+z^N).
```
The baseline only meets clusters within bounded distance of the two ends, where there are only O_(r,t)(1) possible positions and shapes. In the small-support case there is no baseline. No truncation affects any bank cluster, because the final r positions were read. Every cluster away from the endpoint zones contributes to the actual contact weight without cancellation by other clusters or the baseline. Thus at most d−1 free clusters can be singletons. For fixed t each free cluster has O(N) choices of start and O_(r,t)(1) shapes. If t=d, at most d−1 free clusters are possible. If t≥2d and d≥3, their number is at most floor((t+d−1)/2)≤(d−1)t/d. When d=2, there is at most one singleton and t is even, so the bound is t/2. The t=0 case contributes at most one nonzero invisible wall. The expected count at each small t is therefore O(1) after multiplication by p_t. All implicit constants are for fixed r,k, not uniform growth with n.

There exists a partition with only O_(r,k)(1) surviving nonzero sparse patterns. Choose one absolute read at a nonzero wall coordinate of each survivor, deduplicating. These final read locations can be chosen beforehand from the finite model; we do not rely on true inputs being known or on adaptive follow-up. The forest cost was (1−1/d)N, proving the bound. This is an existence proof, not a claim of a near-linear algorithm for finding the best finite partition.

**Scope:** the density result starts at k≥w, where d≥2. Below w other behavior is possible (width 9 at k=2 or 3 already has linearly many raw reads). The localization transfer only asserts optimal density for fixed queries, not an adaptive localization lower bound.

## Replay (462290 checks)

The small sweep checks all singleton witnesses and exhaustively verifies the repaired comparison decoder on five finite choices. The asymptotic constant-repair claim uses the counting proof above.

```js
function mul(s,f){let z=0n;for(let i=0;s;i++,s>>=1n)if(s&1n)z^=f<<BigInt(i);return z}
function pc(z){let c=0;while(z){z&=z-1n;c++}return c}
function pred(x,F,r,n){let y=0n;for(let j=0;j<n;j++)if((x^mul(y,F))&(1n<<BigInt(j)))y|=1n<<BigInt(j);return y}
let count=0;
for(let r=1;r<=40;r++)for(let n=1;n<=44;n++){
 const F=Array.from({length:r+1},(_,j)=>j).reduce((s,j)=>(j&r)===j?s|1n<<BigInt(j):s,0n), cap=(1n<<BigInt(n))-1n;
 for(let j=0;j<n;j++){
  const Y=1n<<BigInt(j),X=mul(Y,F)&cap;
  if(pred(X,F,r,n)!==Y||pc(X)>pc(F)||n-j>r&&pc(X)!==pc(F))throw Error("singleton");
  count++;
 }
}
for(const [r,k,n] of [[3,4,21],[9,4,29],[9,8,19],[2,3,19],[2,4,19]]){
 const F=Array.from({length:r+1},(_,j)=>j).reduce((s,j)=>(j&r)===j?s|1n<<BigInt(j):s,0n);
 const ys=Array.from({length:n},(_,i)=>pred(1n<<BigInt(i),F,r,n)),d=1+Math.floor(k/pc(F)),N=Math.floor((n-r)/d)*d;
 let anchors=((1n<<BigInt(n))-1n)^((1n<<BigInt(N))-1n);
 const blocks=Array.from({length:N/d},(_,j)=>Array.from({length:d},(_,i)=>i*(N/d)+j).reduce((s,j)=>s|1n<<BigInt(j),0n));
 function run(repair){
  function rec(start,left,y){if(y&&!(y&anchors)&&blocks.every(b=>!(y&b)||(y&b)===b)){
    if(!repair)throw Error("unresolved pattern");
    anchors|=y&-y;
  }
  if(!left)return;
  for(let i=start;i<n;i++){count++;rec(i+1,left-1,y^ys[i]);}
  }
  rec(0,k,0n);
 }
 run(true);run(false);
}

console.log(count);
```
