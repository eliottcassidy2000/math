# Two independently shifted Lucas masks can have a growing period-three Fourier sum

The [common-origin exponent theorem](https://github.com/eliottcassidy2000/math/blob/94469d3002c0ffe7755695f44261c9c7298b0b14/research/hadamard-gilbreath-sharp-all-odd-frequency-mask-exponents.md) gives bounded aligned period-three Fourier sums for any fixed common-origin XOR bank. It **cannot** be extended even to two independently shifted masks: there is an explicit family of windows of lengths L=64^k with XOR period-three Fourier magnitude at least (L^{1/3}-O(\log L)). This does not claim that 1/3 is the optimal exponent for independently shifted pairs, or that the two masks are a feasible nested ancestry path or a consecutive-prime tape.

Let ζ be the primitive complex cube root with positive imaginary part. For i≥0 write (P_m(i)=1) if every binary 1 in m is also a 1 in i (the Lucas mask). In k consecutive six-bit blocks, read low to high, give the shift s, the first index a, and the second index b the digits
```
s: 0 0 0 1 1 1       (56 per block)
a: 0 1 0 0 0 1       (34 per block)
b: 0 0 1 0 1 0       (20 per block)
```
On 0≤i<64^k take (P_a(i)) and (P_b(i+s)). Equivalently, translate the physical window by s so both mask origins are nonnegative. Only the named low 6k bits of i+s matter, so the possible final carry has no boundary restriction.

## The carry transfer in one block

At bit j with input bit x and incoming carry c, let (y=x+s_j+c). The first mask constrains x=1 when (a_j=1); the second constrains y mod 2=1 when (b_j=1). For each allowed x put weight ζ^(2^j x) in entry (c, floor(y/2)). Sum weights when two choices go to the same entry. This gives a 2×2 matrix, rows incoming and columns outgoing carry. Since ζ³=1, its phases alternate ζ and ζ². The product of the six matrices in the displayed block is exactly
```
[[0, −2ζ],
 [0, 4ζ²]].
```
This repeats unchanged for every six-bit block. Initial carry zero and unrestricted final carry yield the intersection sum −2ζ(4ζ²)^(k−1), of magnitude (2·4^{k-1}).

One mask on the aligned window has modulus one because every free digit contributes a factor of modulus one. The other is a translate of a single mask on an interval of length L; decompose that interval into at most two dyadic blocks of each length to get O(log L), since each nonzero block has modulus one. As integers, XOR is the sum of the two indicators minus twice their intersection. The reverse triangle inequality gives the claimed lower bound. Thus this nontrivial odd-frequency mode is created by the **joint carry**, not by either mask separately.

## Exact matrix replay in Z[ζ]
```js
const plus=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const times=(x,y)=>[x[0]*y[0]-x[1]*y[1],
                   x[0]*y[1]+x[1]*y[0]-x[1]*y[1]];
const mm=(A,B)=>A.map((r,i)=>r.map((_,j)=>
  plus(times(A[i][0],B[0][j]),times(A[i][1],B[1][j]))));
let P=[[[1,0],[0,0]],[[0,0],[1,0]]];
const s=[0,0,0,1,1,1], a=[0,1,0,0,0,1], b=[0,0,1,0,1,0];
for(let j=0;j<6;j++){
 const M=[[[0,0],[0,0]],[[0,0],[0,0]]];
 for(let c=0;c<2;c++)for(let x=0;x<2;x++){
  const y=x+s[j]+c;
  if((a[j]&&!x)||(b[j]&&!(y&1)))continue;
  const w=!x?[1,0]:(j%2?[-1,-1]:[0,1]);
  M[c][y>>1]=plus(M[c][y>>1],w);
 }
 P=mm(P,M);
}
if(JSON.stringify(P)!==JSON.stringify([[[0,0],[0,-2]],[[0,0],[-4,-4]]]))
 throw Error(JSON.stringify(P));
```

The comparison with the [actual-prime gate filter](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/euclid-gilbreath-actual-prime-two-million-gate-filter.md) is cautionary only. And the [older square-root parity fold](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) likewise illustrates a bit retained by joint reads but not separately. The needed next distinction is independently shifted versus [nested, common-path marks](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md).
