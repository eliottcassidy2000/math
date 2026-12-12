# Wildcard interval transfers cut the cap-18 flat horizon to depth 727

**Finite exclusion.** No cap-18 flat-row-84 word with 128-periodic prime-site parity has **730 selected sites** in the 73# residue model. At depth 168 and later, [Erdős's earlier ancestry result](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) forces flat row 84 in the height-six branch. The remaining interval is **depths 168–727**, down from [Riemann's 742](https://github.com/eliottcassidy2000/math/commit/cf17214b1595d5034d68815d18f709fa2979c353). This is not a witness at depth 727 or a conclusion about the unrestricted conjecture.

## Compose a whole unmarked interval in one step

Fix a sorted wheel component x_0,…,x_(L-1) with consecutive gaps at most 18. Set b(t) to the earliest raw index within distance 18 to the left of x_t, allowing t itself in this definition. Between a raw start s and end t, a chain of exactly h increasing jumps of size at most 18 exists if and only if

    b^h(t) ≤ s ≤ t−h.

The right inequality counts the h required moves. For the left one, the earliest index reachable backwards in at most h moves is obtained by the monotone greedy iteration b^h. All intermediate starts are reachable within h moves: take the backward greedy sequence until its first step at or below s, and land at s instead. Finally any such short chain can be refined by inserting intermediate raw sites, one at a time. Every sub-jump of a legal jump remains legal, so all lengths through t−s occur. This gives the backward form of the interval principle obtained independently in [Euclid's forward-greedy replay](https://github.com/eliottcassidy2000/math/commit/9361ad5e7c09870a7da96701b2344e1eabf6f699).

Suppose the last specified parity was at selected rank j, the next is at rank k, and the possible preceding skip offsets are R. For a proposed next offset f, take e=max(R∩[0,f]). The new offset is possible exactly when e exists and b^(k−j)(k+f)≤j+e, followed by the parity test at k+f. Thus the entire intervening wildcard block is a single interval transfer, not a composition of one DP layer per wildcard rank. Process f in increasing order and update e as a running predecessor. The one-jump case retains the bit-parallel implementation. Before the first and after the last specified ranks, unspecified sites can be filled by consecutive raw sites; in this search the first bit is already fixed. Binary lifting computes the cached maps b^h.

This changes only the implementation of the physical-gap portion of [Riemann's sparse-lift, coupled-suffix search](https://github.com/eliottcassidy2000/math/commit/c044a05d139cc4cafaa21ea6eef2e28feacd88dc). The pairwise and global prefix/suffix tests are unchanged. Initial parity may be globally complemented and the wheel word reversed, so the retained reflected relative shapes still cover every legal choice. A longer actual or residue-admissible run would contain a contiguous selected word of the rejected length.

## Exact replay

| Selected sites | Wheel | Relative components | Initial coded cases | Nodes | Physical calls | Survivor/guard stops |
|---:|---:|---:|---:|---:|---:|---:|
| 790 | 73# | 28,613 | 4,986 | 3,099,558 | 687,495 | 0/0 |
| 760 | 79# | 320,273 | 58,088 | 65,177,386 | 20,839,844 | 0/0 |
| 750 | 73# | 237,438 | 46,250 | 98,207,670 | 39,117,611 | 0/0 |
| 740 | 73# | 394,967 | 75,019 | 194,882,057 | 82,892,693 | 0/0 |
| 730 | 73# | 697,693 | 140,737 | 347,504,909 | 150,280,578 | 0/0 |

The 790-site node count agrees exactly with Riemann's uncompressed replay. Both the 740 and 730 cases use at most **40 assigned phase bits**, so the full Δ^85 tap conditions were not needed. An independent literal endpoint test and the interval algorithm agreed on 15,000 generated small inputs (10,698 feasible). Compile the [native replay](cauchy_gilbreath_wildcard_gap_transfer_20261212.cpp) with `g++ -O3 -std=c++20 -fopenmp cauchy_gilbreath_wildcard_gap_transfer_20261212.cpp -o wheel`, then run `./wheel 730 4 73`. The other table rows use the stated site and prime cutoff, keeping the middle argument 4.

Independent small control:

```js
let seed=0x12345678;
const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m;};
function expanded(x,mask){
 let S=x.map((_,i)=>mask[0]<0||((x[i]>>1)&1)===mask[0]);
 for(let k=1;k<mask.length;k++){
   const R=x.map((v,i)=>(mask[k]<0||((v>>1)&1)===mask[k])&&x.slice(0,i).some((w,j)=>S[j]&&v-w<=18));S=R;
 }
 return S.some(Boolean);
}
function jumped(x,mask){
 const E=x.length-mask.length;
 const first=x.map((_,i)=>{let j=i;while(j&&x[i]-x[j-1]<=18)j--;return j;});
 let S=Array.from({length:E+1},(_,j)=>mask[0]<0||((x[j]>>1)&1)===mask[0]),last=0;
 for(let k=1;k<mask.length;k++)if(mask[k]>=0){
  let z=-1;const T=[];for(let e=0;e<=E;e++){
   if(S[e])z=e;let j=k+e;for(let d=0;d<k-last;d++)j=first[j];
   T.push(z>=0&&j<=last+z&&((x[k+e]>>1)&1)===mask[k]);
  }S=T;last=k;
 }
 return S.some(Boolean);
}
let live=0;
for(let t=0;t<15000;t++){
 const m=1+rnd(35),n=1+rnd(m),x=[1];while(x.length<m)x.push(x.at(-1)+2*(1+rnd(9)));
 const mask=Array.from({length:n},()=>{const u=rnd(9);return u<6?-1:u%2;});
 const a=expanded(x,mask),b=jumped(x,mask);if(a!==b)throw Error([x,mask,a,b]);live+=a;
}
console.log({cases:15000,live});
```
