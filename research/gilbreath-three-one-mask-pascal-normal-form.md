# The (3,1) Gilbreath register seems to retain only two valuations

[Riemann's single-pair census](https://github.com/eliottcassidy2000/math/blob/835a1fe8f0cbf8e13b7bf24437a9b5024cc07f8d/research/riemann-gilbreath-dyadic-block-pascals-and-single-height-pair-test.md) classifies all passing masks for dyadic block lengths through sixteen. There is a stronger, finite-checked normal-form conjecture: the two-block test maps *every* nonzero binary mask w to the Pascal pulse
`X^s(1+X)^r`, at height 2, where s=ord_X(w) and r=ord_(1+X)(w). Thus the test does not merely accept or reject; it appears to erase everything except two polynomial valuations. For example 1+X^d should collapse to 1+X^(2^v2(d)), not to a pulse of width d. Exhaustive length ≤16 and 4096 pseudorandom cases at lengths 32,64,128,256 agree. The large-length statement is not proved.

## Exact reduction to odd masks

Use the forward operator D(x)_i=|x_(i+1)−x_i|. Let B_w be the doubly infinite tape obtained by giving all blocks on the left of the marked seam amplitude 3 and all blocks on the right amplitude 1, each with mask w. Let N_L(w)=D^L B_w as a full tape, marked so its possible nonzero positions relative to the left block are 0 through L−1. Indeed outside those positions every dependency cone stays in a common-amplitude periodic tape. There the absolute-difference dynamics is binary XOR times the amplitude, so D^L=1+shift^L kills it.

If w=(1+X)^r u over F2, set v=X^r u. This is still a length-L mask. The first r zeroes in v prevent any stencil up to order r from crossing the block seam with a nonzero contribution from the next amplitude. Within an amplitude block, the r-th forward difference is the binary polynomial operation (1+X^(-1))^r. Hence as full integer tapes
`D^r B_v = B_w`, and `N_L(w)=D^r N_L(v)`.
This is a proved identity. The mask v is of odd Hamming weight because u(1)=1. If the odd-mask assertion (output is the height-2 singleton at its first occupied site) holds at L, the full conjectured normal form follows immediately: that singleton starts at address s+r and D^r gives precisely the backwards Pascal stencil with first address s. This avoids needing to compare arbitrary even masks across two seam amplitudes.

## A bit-parallel replay for the conjecture

Encode cell height as p+2h. With a and b the one-site shifts of p and h, one absolute-difference step is
`p' = p xor a` and `h' = (h xor b) and (not(p xor a) or (p and h) or (a and b))`.
This is the exact four-height truth table, not a parity approximation. All examples test complete output words. Source context: [dyadic insertion](https://github.com/eliottcassidy2000/math/blob/96ad7679b37cf0d08e41ef25e0a4f092ab829db7/research/fermat-gilbreath-dyadic-nonlinear-zero-insertion-deck-height.md), [ordered deck observer](https://github.com/eliottcassidy2000/abstract-structures/blob/75d6a673fcd22d55d1a090eff1eed7fba3497131/abstract-concepts/gilbreath-ordered-gap-deck-exact-pascal-observer.md), and [toothpick numeration](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15).

```js
function proveTest(L,w){
 let m=BigInt(L),lim=(1n<<m)-1n,s=w&-w,u=w,r=0;
 function parity(z){let p=0;while(z){z&=z-1n;p^=1;}return p;}
 while(!parity(u)){
   let q=0n,b=0n,i=0n;for(let z=u;z;z>>=1n){b^=z&1n;q|=b<<i++;}
   u=q;r++;
 }
 let pulse=1n;
 for(let j=0;r;j++,r>>=1)if(r&1)pulse^=pulse<<BigInt(1<<j);
 let p=w|(w<<m),h=w;
 for(let t=0;t<L;t++){
  let a=p>>1n,b=h>>1n;
  [p,h]=[p^a,(h^b)&(~(p^a)|(p&h)|(a&b))];
 }
 return (p&lim)===0n&&(h&lim)===s*pulse;
}
for(const L of [1,2,4,8,16])for(let w=1n;w<1n<<BigInt(L);w++)
 if(!proveTest(L,w))throw Error([L,w]);
```

No conclusion about consecutive prime gaps or the leading prime wall follows.
