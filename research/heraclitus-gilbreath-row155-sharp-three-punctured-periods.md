# Three near-uniform fault budgets from the 76-read Gilbreath bank

Take the actual twenty-word language and the balanced length-76 distance-40 bank of [Kaczynski's exact uniform construction](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md). Let f(d) be the minimum fixed physical XOR bank of pair distance d for this same language. For every k≥1:
```
d           40k−3   40k−2   40k−1   40k
f(d)         76k−4   76k−3   76k−1   76k
```
Also 76k−7≤f(40k−4)≤76k−6. In the (t,e) fault convention substitute d=2t+e+1. These exact residues work from the first period, not only eventually.

## Lower bounds

There are 190 word pairs. Each read separates at most 100 (a 10|10 cut). So 100f(d)≥190d. For odd d, split the returned words by parity. At most 100 pairs have odd distance, so at least 90 pairs have even distance ≥d+1. Thus 100f(d)≥190d+90 when d is odd. Taking ceilings gives each claimed exact value and the lower endpoint at 40k−4.

In the tight case d=40k−1, these inequalities give more: every column must be balanced, the word parities must split 10|10, cross pairs have distance exactly d and same-side pairs d+1. Appending overall parity produces a balanced uniform bank at distance 40k. Conversely deleting any one read from any such uniform bank is optimal. Thus this whole near-uniform residue class is characterized by a reversible one-read edit, without requiring uniqueness of the uniform design.

## Punctures in the published bank

Start with k concatenated copies of the original uniform bank. Delete the following masks just in the first copy. They are in the original rank-15 coordinates; choose the corresponding physical XOR masks from the source.
```
target loss   deleted masks
1             847
2             11754 17454 27076
3             11754 7652 5723 2993
4             11754 17454 27076 12446 21221 25211
```
The two three-mask groups used here are XOR circuits. In each, a pair has an even number of separating reads, hence loses at most two. The four-mask deletion has no pair separated on all four coordinates, so it loses at most three. For both checks use the original exact 20-word coordinates. Exhausting unordered four-coordinate deletions in the displayed 76-read list gives 162 with diameter at most three, counting occurrences of repeated reads separately.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const checks=[
 [1,[847]],
 [2,[11754,17454,27076]],
 [3,[11754,7652,5723,2993]],
 [4,[11754,17454,27076,12446,21221,25211]]
];
function bit(x){let b=0;for(;x;x&=x-1)b^=1;return b}
for(const [want,M] of checks){
 let max=0;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)
  max=Math.max(max,M.reduce((s,m)=>s+bit(m&(C[i]^C[j])),0));
 if(max!==want)throw Error(String({want,max}));
}
```

The proof uses the actual folded word language and the given physical cut list. It neither identifies every remaining residue nor makes a claim about infinite Gilbreath renewal.
