# The only synchronized sevenfold common-tail ray

[The common-tail splice construction](https://github.com/eliottcassidy2000/abstract-structures/blob/f98dd66f0379b9be5fe86b356889ece679345e32/abstract-concepts/chan-pak-common-tail-exact-sevenfold-rays.md) gives 11·2^r+9 and 77·2^r+63. These are the **only** exactly synchronized sevenfold affine rays of the form H(1 0^r w) for fixed suffixes, up to shifting the origins of r and deleting trailing inactive ones. This does not restrict isolated pairs, or constructions with different moving pieces.

Number the bits of w from the left starting at zero and write Z(w) for the sum of 2^j over zero bits. Then H(1 0^r w) = (1+Z(w))2^r+H(w), for r≥1. For each A≥1 define F(A)=H(w), where the bits of w are the complementary bits of A−1 in least-significant-first order, stopping at the highest one of A−1. Extra trailing ones do not change H. Initial zeros have no effect either, so F(2A)=F(A). Matching affine slopes after any fixed shift of the r origins therefore requires the odd slopes A and 7A; matching intercepts requires F(7A)=7F(A).

## Six bits turn the unbounded problem finite

Write A−1=64V+a−1 with a odd in [1,63]. Then 7A−1=64(7V+c)+b, with c=floor((7a−1)/64) and b=(7a−1) mod 64. Write u,u' for the complementary, least-significant-first six-bit words of a−1 and b, and U,U' for their ordinary big-endian values. Splitting a word into two parts gives H(uv)=H(u)+U·V+E, where E=H(v)−1 plus the possible adjacent 10 at the split. This is the [two-ended product rule](https://github.com/eliottcassidy2000/math/blob/32c7ab7695cefd76caee382f1da2378605eda8bd/research/hardy-chan-pak-one-tail-square-root-exact-target-decoder.md). If V≥1, the suffix length L has 2^(L−1)≤V and H(v)≤2^L−1 (sorting the ones before the zeros maximizes H at fixed composition), hence 0≤E≤2V−1. For V≥1 both suffixes are nonempty.

Put d=U'−U and K=H(u')−7H(u)+cU'. Then
```
F(7A)−7F(A) = 7dV+K+E'−7E.
```
For d>2 this is at least 7(d−2)V+K+7. For d<−2 it is at most 7(d+2)V+K+2c−1. The 32 six-bit residues give min |d|=6. In each case the appropriate bound is already strictly positive or strictly negative at V=1, and moves farther from zero thereafter. The remaining 32 odd A<64 give only A=11, F(11)=9. The partners' normalized suffixes are 1010 and 1100110. Multiplying slopes by two just adds an initial zero to the suffix, which can be absorbed into the spacer.

```js
const bits=(z,l)=>Array.from({length:l},(_,i)=>1-((z>>i)&1));
const val=w=>w.reduce((p,b)=>2*p+b,0);
function h(w){let p=0,H=1,last=0;
  for(const b of w){if(!b) H+=p+last;p=2*p+b;last=b;}
  return H;
}
const f=A=>h(bits(A-1,32-Math.clz32(A-1))); // only needed below 441
const witnesses=[];
for(let a=1;a<64;a+=2){
  const u=bits(a-1,6),v=bits((7*a-1)%64,6);
  const c=Math.floor((7*a-1)/64),d=val(v)-val(u);
  const K=h(v)-7*h(u)+c*val(v);
  if(!(d>2 && 7*(d-2)+K+7>0 ||
       d< -2 && 7*(d+2)+K+2*c-1<0)) throw Error(a);
  if(f(7*a)===7*f(a)) witnesses.push([a,f(a)]);
}
if(JSON.stringify(witnesses)!=="[[11,9]]") throw Error(witnesses);
```

## Why a finite certificate exists for any fixed odd multiplier q>1

Take the order-reversing digit read as a continuous map from odd 2-adic integers to [0,1]: send B to the binary fraction with digits of −B, starting with its lowest bit. The reads for B and qB are distinct on this compact domain. Equal sequences would give B=qB in the 2-adics, impossible for B odd. Distinct sequences reading the same real must be the two dyadic expansions, with tails all zeros and all ones. That would make −B and −qB ordinary integers of opposite signs, impossible for positive q. Thus the separation has a strictly positive minimum. At a sufficiently long finite prefix, the integer read difference has absolute value >2 in every odd residue. The same two-sided estimate with q in place of 7 then bounds V in every residue. So there are only finitely many normalized synchronized suffix pairs for each fixed odd q>1, with an effective search that stops. This is finiteness for a particular affine splice, not the Chan–Pak conjecture.

The useful transfer from the signed Collatz table work is to preserve the carry c rather than identify a shared residue with a shared state. The paired reads mirror the [Ferrers-defect calculation](https://github.com/eliottcassidy2000/math/blob/eb53a560ac888c4adba1eb999a620cb33588527b/research/chan-pak-common-tail-ferrers-defect-local-formula.md): the two sides cannot be replaced by a single area statistic.
