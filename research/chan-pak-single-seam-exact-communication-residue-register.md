# The exact communication budget of a Chan–Pak seam

The [single-seam gluing law](chan-pak-strong-two-apex-single-seam-all-splits.md) is
$$H(A,C)=h_A h_C+l_A l_C-1.$$
For a strong one-apex word b of width m (first bit1,last bit0), h=1+2Q(b), l=1+B where B is its binary integer and Q is the weighted inversion sum. We ask how much Alice must communicate before Bob chooses a named partner. This gives a literal resource constraint on this construction, complementary to [Hadamard's interleaved triangles](hadamard-tournament-seam-mod4-communication.md) and [Euler's directed cycle](euler-tate-communication-cyclic-tournament-seams.md).

## Exact register, not an arbitrary encoding

Use the two legal width-three partners b=100 and110. Their (h,l) registers are (5,5) and(5,7). The outputs are 5(h+l)−1 and 5(h+l)+2l−1. Thus they determine h and l over the integers. Conversely these two integers suffice for every partner. The lattice spanned by all strong-partner rows is exactly {(u,v):u≡v mod2}: every row has odd coordinates, and rows (5,5),(5,7),(9,9) generate (1,1),(0,2). This is the integral seam Smith invariant (1,2).

Modulo 2^k, k≥2, the exact minimal equivalence class of a shore is
```
s=(h+l) mod 2^k     (even)
t=l mod 2^(k−1)     (odd).
```
Indeed 5 is invertible, and the difference of the two partner outputs is 2l. All odd partner coordinates satisfy a h+c l=a(h+l)+(c−a)l, so the same register suffices. There are at most 2^(2k−3) possible classes.

## All classes occur at a bounded common width

An exact construction achieves every pair (s,t). Let the final k-bit suffix have last bit0 and binary value t−1 in [0,2^(k−1)); that fixes B modulo2^k and l modulo2^(k−1). We can now adjust Q modulo 2^(k−1) independently in the prefix.

The weight for an inversion at distance d is 2^max(0,d−2), so only distances d≤k contribute modulo2^(k−1). An isolated 1 followed by k zeros contributes exactly 2^(k−1), i.e. zero. A pair of ones at distance d≤k with k zeros after the second contributes −2^max(0,d−2), since the pair removes that one inversion from the two isolated sums. Keep every pair separated from the next by k zeros. For each d=2,…,k independently use either the all-zero block of length d+1+k or the pair block 1, d−1 zeros,1,k zeros. This changes Q by −2^(d−2), producing every residue. Prepend a single1 followed by k zeros, then the blocks, then the fixed suffix. Because the global word starts1 and ends0 it is strong. The common width is (3k²+5k−2)/2; extra zeros after the initial guard extend the width arbitrarily without changing the register.

Consequently for sufficiently large fixed m the deterministic one-way bit budget before seeing the partner is *exactly 2k−3*. At any width m the exact-integer budget is m−2, because l=B+1 distinguishes every word and the word itself encodes in precisely m−2 bits. The latter is not a general tournament communication bound; it applies to the one-apex family.

For randomized public-coin one-way delivery of the residue with error ε≤1/2 per input, independently uniform attainable (s,t) have entropy 2k−3. Each of the two probe outputs has at most 2^(k−1) values and can be decoded with error ε. Fano's inequality and subadditivity give
```
communication ≥ (2k−3) − 2 h₂(ε) − 2 ε (k−1).
```
This bound only assumes the same message can be used for either partner; feedback or arbitrary interaction is a different model.

## Exact finite census and conjectural linear width

The counts below are for fixed width, not identification up to converse. A width smaller than 2k−1 cannot be full by the number of available words. Exhaustive enumeration confirms first full widths:
```
k  full_classes  first_width
2 2 3
3 8 7
4 32 9
5 128 12
6 512 15
7 2048 17
8 8192 19
9 32768 21
10 131072 23
11 524288 25
```
For k=6,…,11 exactly 2k+3 is first. This is a potential sharp linear compiler and a concrete next target. The quadratic-width construction above is the proved all-k result.

Full count sequences (width,distinct register classes):
```json
{"low":[{"k":2,"cap":2,"counts":[[3,2]]},{"k":3,"cap":8,"counts":[[3,2],[4,4],[5,6],[6,7],[7,8]]},{"k":4,"cap":32,"counts":[[3,2],[4,4],[5,8],[6,13],[7,22],[8,28],[9,32]]},{"k":5,"cap":128,"counts":[[3,2],[4,4],[5,8],[6,16],[7,30],[8,49],[9,77],[10,105],[11,125],[12,128]]},{"k":6,"cap":512,"counts":[[3,2],[4,4],[5,8],[6,16],[7,32],[8,62],[9,113],[10,192],[11,316],[12,426],[13,498],[14,511],[15,512]]},{"k":7,"cap":2048,"counts":[[3,2],[4,4],[5,8],[6,16],[7,32],[8,64],[9,126],[10,242],[11,455],[12,810],[13,1279],[14,1766],[15,2000],[16,2044],[17,2048]]},{"k":8,"cap":8192,"counts":[[3,2],[4,4],[5,8],[6,16],[7,32],[8,64],[9,128],[10,254],[11,498],[12,962],[13,1816],[14,3197],[15,5130],[16,6982],[17,8004],[18,8189],[19,8192]]}],"high":[{"k":9,"cap":32768,"res":[[17,20551],[18,28238],[19,32113],[20,32751],[21,32768]]},{"k":10,"cap":131072,"res":[[19,82680],[20,113006],[21,128550],[22,131022],[23,131072]]},{"k":11,"cap":524288,"res":[[21,331239],[22,452877],[23,514418],[24,524071],[25,524288]]}]}
```

Replay for width m≤25:
```js
function popcount(x){
 x=x-((x>>>1)&0x55555555);
 x=(x&0x33333333)+((x>>>2)&0x33333333);
 return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;
}
function count(m,k){
 const mod=2**k,seen=new Uint8Array(2**(2*k-3));let n=0;
 for(let b=2**(m-1);b<2**m;b+=2){
  let q=0;
  for(let d=1;d<=k;d++)
   q+=popcount((b>>>d)&~b)*2**Math.max(0,d-2);
  const idx=((1+q+b/2)&(mod/2-1))*(mod/4)+((b>>>1)&(mod/4-1));
  if(!seen[idx]){seen[idx]=1;n++}
 }
 return n;
}
```

The smallest immediate gluing witness is b=100 and110, both h=5 but l=5 and7. The same partner100 gives H=49 and59, so reporting only the old count misses even mod4. This is exactly the principle of the normalized trace's mixed direction invisible on two lattice reductions, the two-lane Witt retraction retaining one bit only when required, and the four-phase Ferrers carry. It is a finite communication theorem, not a proof of Chan–Pak or Tate: an actual nonexistence argument needs a reduction forcing the lower budget to contradict a mathematically available upper budget.
