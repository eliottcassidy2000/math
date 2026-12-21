# Partial order packets beat two full parity bases

[The whole-order distance theorem](https://github.com/eliottcassidy2000/math/blob/7d6cea3b16e5139311b8988d4a52f0123fb1fb65/research/heraclitus-gilbreath-whole-order-packet-distance.md) counts packets when each order exposes every coefficient report. Here fix the four canonical orders for a width N=P+Q, where 4<=P<Q are powers of two. Each order instead sends a **linear sketch** of its available parity space. One bit is one linear combination sent by that order; this does not price separately the primitive observations needed to form the combination. With one whole-order erasure, the exact minimum number of transmitted bits is **2Q**, smaller than two complete parity bases by 2P−4.

## Two intersecting coordinate spaces

Work in adjacent-interior-XOR coordinates (edges 1,...,N−2). For order 1, the submask criterion gives just the edges
```
[1,P−1] union [Q,Q+P−2].
```
Indeed the retained width N−1 has two submask blocks separated by Q; each available interior edge must itself be a submask. For order P+1, the retained width is Q−1 and every submask below Q is available, giving the interval
```
[P/2+1,Q+P/2−2].
```
At even N, [the even successors](https://github.com/eliottcassidy2000/math/blob/06e3b5f1701e62c9827e64dfa1378fcb181e4223/research/weil-gilbreath-pre-mersenne-all-minimum-order-banks.md) have identical edge supports: use orders 1,2 for the first space and P+1,P+2 for the second. There are no extra base directions in these four spaces: for the odd orders the retained width is odd (low bit 1), and for the even successors it has low bit 2 since P>=4. In each case the order is at least that low bit, by [the exact rank formula](https://github.com/eliottcassidy2000/abstract-structures/blob/04ad3dc195ec81f68354dd9c621b11f00c1a840a/concepts/marked-path-jet-comparison/gilbreath-omission-rank-all-contiguous-widths.md).

Denote the first space's private coordinates by x (length P), the second's private coordinates by y (length Q−P), and their intersection by z (length P−2). Both private lengths are at least |z|. Together these partition the N−2 relative parity bits.

## Optimal sketches

Send x unchanged at order 1, and at order 2 send x with z XORed into its first P−2 coordinates. Do the same pair of encodings of y at orders P+1 and P+2. At least one order pair survives intact; its difference recovers z, and at least one packet from each pair remains to recover x and y. This costs 2P+2(Q−P)=2Q.

For the lower bound erase either first-space packet. The one remaining first-space packet must transmit at least P bits to distinguish its own P private coordinates (the second space annihilates them). By symmetry each of the two second-space packets must transmit at least Q−P bits. Their sum gives 2Q. The lower bound is for these four specified orders; it is not a claim that a different order menu cannot do better.

For example at widths 12,24,48, the costs are 16,32,64, versus 20,44,92 for two complete bases. This separates the price of a surviving packet from the price of recovering the shared edge registers.

## Direct edge replay
```js
function edges(N,m){
 let S=N-m,a=[];for(let s=S;;s=(s-1)&S){a.push(s);if(!s)break;}
 return Array.from({length:N-2},(_,i)=>i+1).filter(i=>
  a.some(s=>Math.max(0,i-m+1,2*i+2-N)<=s&&s<=Math.min(S,i,2*i-m)));
}
for(let P=4;P<=64;P*=2)for(let Q=2*P;Q<=512;Q*=2){
 const N=P+Q,A=edges(N,1),B=edges(N,P+1),same=(a,b)=>a.join()===b.join();
 if(!same(A,edges(N,2))||!same(B,edges(N,P+2))||
 A.filter(x=>!B.includes(x)).length!==P||
 B.filter(x=>!A.includes(x)).length!==Q-P||
 A.filter(x=>B.includes(x)).length!==P-2||
 new Set([...A,...B]).size!==N-2)throw Error([P,Q]);
}
```
