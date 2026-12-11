# A finite seam pin for the physical two-wing Rule 30 tournament

Suppose an induced self-embedding fixes the left wing pointwise, and the right-wing images are on the nonnegative chain in increasing order. In particular these hypotheses hold if both the left wing and root are fixed. Then right vertex 67 is fixed, and if the root is fixed so are all right vertices 1 through 67. Unlike the seam-free version, the proof uses one cross arc *across* the fold, not an extrapolation of a right prefix.

Use Euclid's fold: the pair (−a,b) reads row max(a,b), site b−a. Let B_t(j) be the register measured from the right edge, so the pair reads B_b(a) when a≤b and B_a(2a−b) when a>b. Write T_j for the seed period of the right register truncated through position j. It is a power of two by triangularity.

For any b with image g(b) write m=min(b,g(b)). The entire common right prefix forces g(b)≡b modulo T_m. If g(b)>b, it follows that g(b)≥b+T_b. Thus for each a in (b,b+T_b] the source arc reads B_a(2a−b) but the target arc must read B_g(b)(a). The test is to attach this seam word to the native right prefix and check that it is even in the orbit of the truncated right register. Every rejected prefix certifies that b cannot move upward. For any finite j between b and b+T_b it suffices to cycle through the T_j/T_b candidate phases.

At b=67 the two relevant prefix periods are T_66=T_67=T_68=2^28. A move below 67 is impossible: among the nonnegative chain g(67)≥66, but g(67)=66 violates the period at 66. An upward move requires the phase b modulo T_68. At a=68 its target read is therefore B_67(68)=1, while the source read is B_68(69)=0. This one seam contact pins 67. With fixed root and increasing positive right map, g(b)≥b on the right; now g(67)=67 implies g(b)=b for every b≤67. No conclusion is claimed for right vertices beyond this finite prefix or for embeddings that move the left wing.

## Exact replay of the short certificate

The packed update is x↦x XOR ((x<<1) OR (x<<2)); only three 32-bit words are needed up through position 68. Positive periods are powers of two, so checking the half-period and full-period return is enough. The loop uses constant memory.
```javascript
let u=1n, s, r;
for(let t=1;t<=68;t++){
  u ^= (u<<1n)|(u<<2n);
  if(t===67)s=(u>>68n)&1n;
  if(t===68)r=(u>>69n)&1n;
}
if(s!==1n||r!==0n)throw Error("seam");
let l=1,m=0,h=0;
for(let t=1;t<=2**28;t++){
 const a=l,b=m,c=h;
 l=(a^((a<<1)|(a<<2)))>>>0;
 m=(b^((b<<1)|(a>>>31)|(b<<2)|(a>>>30)))>>>0;
 h=(c^((c<<1)|(b>>>31)|(c<<2)|(b>>>30)))>>>0;
 if(t===2**27 && (l!==1||m!==0||(h&31)!==20))throw Error("half-period");
 if(t===2**28 && (l!==1||m!==0||(h&31)!==0))throw Error("period");
}
```
At the half-period the extra low bits in the third word are positions 66 and 68. Since they do not vanish at 66, all three chosen prefix periods are full. At the full period the first 69 slots are exactly the seed.
