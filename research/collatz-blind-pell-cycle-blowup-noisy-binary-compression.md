# Noisy binary compression of the fine-address blind Pell cycle

Retain the full 199-adic address, trusted. The sender of the 601^b address does not see that first read. Recover the branch, exponent mod 25, and both local fine addresses, correcting one wrong bit in a fixed binary packet from the second reader. The [exact noiseless graph](https://github.com/eliottcassidy2000/math/blob/7b53262e5528bda5d963e4b8f3021c7aab12b0dd/research/collatz-blind-pell-fine-address-fixed-compression-odd-cycle-blowup.md) is the 25-cycle with each vertex replaced by an n-clique, where n=601^(b−1).

**The exact packet size is 15 bits at 601², 25 at 601³, and 101 at 601^11.** More generally let L be the least integer with 12·2^L ≥ 25n(L+1). The optimum is either L or L+1. The largest trusted fiber alone only excludes 99 bits at b=11, not 100.

## Packing on the whole cycle

Assign a packet to each of the 25n possible second symbols. Distances along ambiguity edges must be at least three. For each received word w, all second symbols with packets within distance one of w form an independent set of the blown-up cycle, of size at most 12. Count incidences. Each second symbol accounts for ℓ+1 received words, and each of the 2^ℓ received words accounts for at most 12 symbols. Therefore 25n(ℓ+1)≤12·2^ℓ. This proof allows repeated packet values on nonadjacent vertices. For t wrong bits the same argument uses the radius-t Hamming ball volume.

## Explicit upper bound

The noiseless palette has C=ceil(25n/12) colors. A length-ℓ binary parity-check code with r=ceil(log₂(ℓ+1)) check bits has 2^(ℓ−r) words and distance at least three: choose distinct nonzero columns including an r-column basis. Send a codeword for the proper color. At ℓ=L+1 this always works: 2^ceil(log₂(L+2)) ≤ 2(L+1), so the integer code size is at least ceil(25n/12). At b=2,3,11 it already works at ℓ=L. At b=1 the [odd-cycle construction](https://github.com/eliottcassidy2000/math/blob/b8882ea668edc906fc01a288f241b6aaf1b4eb64/research/collatz-pell-optimal-faulty-binary-packets-on-reflection-paths-and-cycles.md) gives the exact four bits.

```js
function bounds(b){
 const n=601n**BigInt(b-1), C=(25n*n+11n)/12n;
 let L=1;while(12n*(1n<<BigInt(L))<25n*n*BigInt(L+1))L++;
 let U=L;while((1n<<BigInt(U-Math.ceil(Math.log2(U+1))))<C)U++;
 return [L,U];
}
for(const [b,w] of [[2,15],[3,25],[11,101]])
 if(bounds(b).join()!==[w,w].join())throw Error("sharp length");
for(let b=1;b<=100;b++)if(bounds(b)[1]-bounds(b)[0]>1)throw Error("gap");
```

This counts packet bits, not corrupted whole prime-power reads.
