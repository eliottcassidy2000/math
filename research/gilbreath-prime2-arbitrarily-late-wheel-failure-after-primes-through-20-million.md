# An arbitrarily late prime-2 failure survives a fixed wheel and an exact 20-million prefix

This is a countermodel to proving the wall from **a fixed finite wheel, uniform bounded gaps, and that finite prime prefix alone**. It is not a counterexample on the actual primes. Keep every prime through **19,999,999** as the initial segment. For either Q=105 or Q=1155 there are continuations that keep every later candidate coprime to 2Q and have one fixed finite gap bound, but first fail at arbitrarily late ranks. In fact the first failure ranks form an explicit progression.

Work with half-gaps g_i from prime 3. The actual prefix has K=1,270,605 half-gaps. After p=19,999,999 append a bridge of half-gap Q−1, then take constant half-gaps Q. Since p≡19 mod 2Q, all new candidates then have residue 17 mod 2Q. The bridge-to-plateau first difference is one. The whole half-gap array of this infinite background is binary by depth R: R=161 for Q=105, R=2249 for Q=1155. This is a finite seam check, not an infinite evaluation:
- wholly left of the seam, the actual finite prime array is binary at depth 161 (see the [sparse hot-origin census](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_sparse_hot_provenance_forest_20261214.md));
- wholly inside the plateau every positive-depth entry is zero;
- the only other windows at depth R start between K−R and K inclusive, and the replay checks them all.

All ordinary wall entries before R are those of the original verified prime prefix, since the seam is much farther right. Every later background wall entry is one by binary propagation. Thus an actual first failure can be placed at a much later *synthetic* append, rather than only drawing a large isolated discrepancy.

## Choose the late append exactly

At depth R the infinite row has finite binary support at positions 0,…,K. On this support the binary shift E is nilpotent, so I+E has period dividing L=2²¹, the first power of two greater than K. Choose the old final half-gap index n=L−1+R+kL with k≥0. Its right-edge controls at depths 1,…,R−1 are zero because the endpoints are well inside the plateau. The later controls involve only a fixed number of positions on the support: at depth j≥R the starting column is n−j, and when it lies on the support the value depends on j−R only modulo L. Thus the sum of all integer controls is independent of k. For k=0 it is Q plus the Hamming weight of the binary Pascal transform of the reversed length-L row-R prefix. This is a subset-XOR transform, not a signed inequality.

| odd wheel Q | binary depth R | old endpoint index n at k=0 | total control charge S | pulse half-gap b | new normalized apex b−S |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 105 | 161 | 2,097,312 | 636,151 | 636,195 | 44 |
| 1155 | 2249 | 2,099,400 | 636,389 | 636,405 | 16 |

Replace the next plateau gap by b, the smallest multiple of Q exceeding S+1. It retains the same wheel residue. Since b>S, every successive absolute fold simply subtracts its control (no sign change), and the new half-gap apex is b−S>1. The old wall was one, so the first failing ordinary row is n+3, with leading value 87 or 31 respectively. These first failure rows recur at increment L. Continuing with gap Q after the pulse gives an infinite wheel tape with all physical gaps at most 1,272,810. Thus the pulse height need not grow with the time at which it first fails. For arbitrarily late enough k, it even lies below any prescribed eventually increasing unbounded gap envelope; this does not assert the right sparse prime density or completeness.

## Replay of the bridge and pulse

The actual-prefix binary row can be read from the linked census or checked by starting with the direct sieve below and taking 161 absolute-difference rows. The rest needs only a window of at most 2R+2 for the seam and one binary transform.

```js
const X=20000000,z=new Uint8Array((X>>4)+1);
const mark=x=>z[x>>4]&(1<<((x>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let j=p*p;j<=X;j+=2*p)z[j>>4]|=1<<((j>>1)&7);
const g=[];let last=3;
for(let p=5;p<=X;p+=2)if(!mark(p)){g.push((p-last)>>1);last=p;}
const K=g.length,L=2**21;
if(K!==1270605||last!==19999999)throw Error('prime cutoff');
for(const [Q,R,expected] of [[105,161,636151],[1155,2249,636389]]){
 const window=g.slice(K-R).concat([Q-1],Array(R+1).fill(Q));
 for(let t=0;t<R;t++)for(let i=0;i<window.length-t-1;i++)
   window[i]=Math.abs(window[i]-window[i+1]);
 if(window.slice(0,R+1).some(x=>x>1))throw Error('seam');
 const parity=i=>((i<K?g[i]:i===K?Q-1:Q)&1);
 const row=new Uint8Array(L),sub=[];
 for(let j=R;;j=(j-1)&R){sub.push(j);if(j===0)break;}
 for(let i=0;i<=K;i++)for(const j of sub)row[L-1-i]^=parity(i+j);
 for(let h=1;h<L;h*=2)for(let a=h;a<L;a+=2*h)for(let i=a;i<a+h;i++)row[i]^=row[i-h];
 const S=Q+row.reduce((s,x)=>s+x,0);
 if(S!==expected)throw Error('pulse');
 console.log(Q,R,S,Q*(Math.floor((S+1)/Q)+1));
}
```

The genuinely arithmetic front remains the [full entrance interval through the reported Sponaugle cut](https://github.com/eliottcassidy2000/math/blob/173833f7fcd2100e64e56f601799e314d457da26/research/gilbreath-complete-entrance-interval-through-sponaugle-anchor.md). The countermodel explains what a proof cannot discard: the [Young first-hit distinction](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c) distinguishes the first pulse from a later rejoin; the [cyclic sign clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) keeps its phase under arbitrary delay; and the [Ferrers allocation code](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates doing the final address transport by a reversible submask transform rather than multiplying moduli.
