# A low-bit antichain improves the permanent terminal parity toll

**PROVED and VERIFIED.** The first 65,536 odd-prime labels certify that at every endpoint n≥65,536, every path from the wall to one of its newest 32 gaps skips at least **487 odd siblings**. The [single-half certificate](https://github.com/eliottcassidy2000/math/blob/90f20a376d4f974e224314245d11cc6fcb11920d/research/gilbreath_terminal_finite_prefix_uniform_budget_certificate_20261214.md) yields 406 from the same prefix. With 131,072 labels the strengthened lower bound for the same width is 1,048. The finite tests certify *every future endpoint*, not just those in a finite interval.

## Why the bounds from disjoint windows can sometimes add

Use [Kaczynski's selected-phase reduction](https://github.com/eliottcassidy2000/math/blob/90f20a376d4f974e224314245d11cc6fcb11920d/research/gilbreath_terminal_finite_prefix_uniform_budget_certificate_20261214.md). For powers of two P,L, if n≥PL and a backward path makes at most r≤P−1 right deletions and skips H odd siblings, then the first L labels in the selected phase a=n mod P are an XOR of at most H+r+1 moving Lucas columns. In that phase the read addresses are consecutive decreasing integers, starting at floor(n/P)−1. Each column is the test that a fixed binary mask is a submask of the read address. The phase word uses only the first PL forward prime labels.

Split the address interval into its maximal aligned dyadic blocks. For a block of size 2^k, the high bits of the read address are fixed. Each Lucas column restricts either to zero or to the Pascal column whose label is its mask reduced modulo 2^k. Apply the involutory Pascal transform to the observed label word on the block, reading the block in *increasing address order*. Each lit coefficient at address u forces at least one original moving column whose low k bits equal u.

Put all these requirements into a trie ordered by **low-bit truncation**, not by comparability of prime addresses: a node (k,u) is an ancestor of (k',u') exactly when k≤k' and u' mod 2^k=u. One original moving column can supply only a single chain of requirements. Hence the number of maximal required nodes, which are pairwise incomparable, is a lower bound on the number of moving columns. This is stronger than requiring each block separately and never adds two demands that the same column could meet. It deliberately forgets whether the necessary high-bit activation and XOR cancellations can also be realized. [Shannon's one-borrow cut](https://github.com/eliottcassidy2000/math/blob/70268cd6c50fea3fda4817493bf3d0cea9faee/research/gilbreath_finite_prefix_terminal_toll_certificate_20261214.md) keeps more information at a different stage; this antichain uses only aligned full-block transforms.

For completeness, taking all maximal aligned blocks already includes the constraints from smaller aligned subblocks: restriction of a known Pascal column inside an aligned larger block is either zero or its low-address reduction. Every required subblock address is therefore an ancestor of some address already required by its enclosing block.

The block sizes and phase word positions depend only on a and z=(floor(n/P)−1) mod L. Minimize the antichain size over these two finite variables. Call the result W. Then H≥W−r−1 for all later endpoints; the full integer toll is at least H.

## Exact prime data

| P | L | first certified n | W | minimum toll for width P |
|---:|---:|---:|---:|---:|
| 16 | 2048 | 32768 | 533 | 517 |
| 32 | 2048 | 65536 | 519 | 487 |
| 64 | 2048 | 131072 | 523 | 459 |
| 32 | 4096 | 131072 | 1080 | 1048 |

Here is a standalone replay. The Pascal transform acts on bitmask labels by sending each subset coordinate to its supersets; each bit update uses only the source half of its dimension. To count maximal nodes, process the levels downwards and OR together the two halves when projecting the covered set to its parents.

```js
function bounds(P,L,bits) {
  const lg=Math.log2(L), mask=Array.from({length:lg+1},(_,k)=>(1n<<BigInt(2**k))-1n);
  const pop8=Uint8Array.from({length:256},(_,i)=>i.toString(2).replace(/0/g,"").length);
  function pop(x){let w=0;for(;x;x>>=8n)w+=pop8[Number(x&255n)];return w;}
  const layouts=Array.from({length:L},(_,z)=>{
    const b=[];
    for(let t=0;t<L;){
      const h=(z+L-t)%L+1, m=Math.min(h&-h,2**(31-Math.clz32(L-t))), k=31-Math.clz32(m);
      b.push([k,t]); t+=m;
    }return b;
  });
  let W=L, witness;
  for(let a=0;a<P;a++){
    const table=mask.map((m,k)=>{
      const len=2**k,res=[];let c=0n;
      for(let t=0;t<L;t++){
        c=((c<<1n)|BigInt(bits[a+P*t]))&m;
        for(let j=1;j<len;j*=2)c=(c^(c<<BigInt(j)))&m;
        if(t>=len-1)res.push(c);
      }return res;
    });
    for(let z=0;z<L;z++){
      const required=Array(lg+1).fill(0n);
      for(const [k,t] of layouts[z])required[k]|=table[k][t];
      let covered=0n,w=0;
      for(let k=lg;k>=0;k--){
        w+=pop(required[k]&~covered);
        covered|=required[k];
        if(k>0)covered=(covered|(covered>>BigInt(2**(k-1))))&mask[k-1];
      }
      if(w<W){W=w;witness=[a,z];}
    }
  }
  return {W,uniform:W-P,witness};
}
const N=2000000,s=new Uint8Array((N>>1)+1),bits=[];
for(let p=3;p*p<=N;p+=2)if(!s[p>>1])for(let j=p*p;j<=N;j+=2*p)s[j>>1]=1;
for(let p=3;p<=N&&bits.length<131072;p+=2)if(!s[p>>1])bits.push((p>>1)&1);
for(const [P,L,W,toll] of [[16,2048,533,517],[32,2048,519,487],
                           [64,2048,523,459],[32,4096,1080,1048]]){
  const got=bounds(P,L,bits);
  if (got.W!==W || got.uniform!==toll) throw Error(JSON.stringify(got));
}
```

This refines a fixed-terminal-band partial theorem. It is not an all-origin parity certificate, which encounters [Weil's twin-prime obstruction](https://github.com/eliottcassidy2000/math/blob/028b76f47f0a7de9a046d45a4e9aba3e73274303/research/weil_gilbreath_parity_only_wall_certificate_would_imply_twin_primes_20261214.md), and gives no proven asymptotic rate for W on actual prime labels.

**Scope of sharpness.** The antichain size is exact when higher-bit activations can be selected independently on each block. Give each maximal demand one column with that low mask and an arbitrary extension. Assign each lit node to one maximal descendant and activate that column in that block. Two distinct lit nodes of a single block have equal length and are incomparable, so no column is assigned to two demands in the block. This realizes every lit coefficient once. True Lucas activations are coupled, so this exactness is only for the relaxed problem.
