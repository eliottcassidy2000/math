# One parity bit replaces eight labels on the width-84 subtrees

For the [2,335 coarse survivors](https://github.com/eliottcassidy2000/math/blob/e787ebd6942e7a53d771c67220b8fe73c8079247/research/collatz-width84-two-residual-prefix66-subtrees.md), the [eight-label final check](https://github.com/eliottcassidy2000/abstract-structures/blob/2ec0cc5ec3ed48023173b57b19c4e33b45956bda/research/collatz-width84-two-prefixes-keep-original-and-dyadic-labels.md) is exactly equivalent to keeping one common label bit that selects a fixed dyadic representative and requiring e=1 modulo 3. Use representatives 23573 mod 131072 for odd and 64920 mod 131072 for even; each is interchangeable with its mate modulo every tested order. Keeping only the bare congruence e mod 2 would discard information and is not equivalent. The original integrality mark contributes the fixed mod-3 condition, not another stored label. This describes the final prime bank, not the five coarse gates that produced the input rows.

Indeed the original modulus is (N=2\cdot3\cdot1523\cdot1614721). For all primes p≤769 in the final bank the norm-one order divides p−χ(6), at most 770, so its gcd with N divides 6. Inside either parity all original exponents are 1 modulo 3. Inside either parity the two old dyadic exponents differ by 65536, which is divisible by the full dyadic part of each such prime order. Generalized CRT with the short ternary clock preserves these equivalences. Thus every local mask is exactly 0, odd, even, or both, with masks 0,51,204,255 in the original bit numbering. Across primes intersect on the same parity label with its fixed representative. It rejects **2,333** without ternary digits and the last **two** at their already frozen x mod 27. Dropping parity altogether leaves 28 without ternary digits and **four** even after the three-digit check. As every mask is a union of the two parity blocks, **every partition mixing parities gives exactly that failure**, while all 225 refinements of the parity partition preserve the full verdict.

The first prime at which the parity quotient can split an actual row's old labels is **9137**. Below it every norm-group bound has gcd with N dividing 6 (check divisibility by 1523; the 1614721 factor is larger), and the old dyadic labels still agree inside each parity. At 9137 the exact unit order is 9138, with no −1 half-turn. The four original exponents, in order, yield squared Pell coordinates 7525, 2123, 2123, 7525. These compare the two marks *within each parity*. On the same 2,335 inputs, 609 pass neither coordinate and 613 pass both, but 562 accept only 2123 and 551 accept only 7525. For example, on the first prefix with h=54 and suffix `000011101111101011`, the reads are 4586 (nonsquare) and 1015 (square). This loss at a larger prime is an arithmetic label split, not a need for extra precision at 769 and below.

## Replay

Start with the two pasted source blocks in the eight-label note, up to the definition of `rows` from the first and through `const B=X.map(x=>primes.map(p=>masks(p,x)));` in the final bank of the second. Keep the `gcd`, `eq`, `E,S,N,L`, `orbit`, `primes`, and `orb3` declarations of its outer replay. Append:

~~~js

const details=[];
for(const row of rows){
 const i=row.i,[F,A,C]=[row.F,row.A,row.B].map(BigInt),z=[[],[]];
 for(const {p,pb,W,sq} of B[i]){
  const u=Number(v_mod(F*A,pb)),v=Number(v_mod(F*C,pb));
  for(let k=0;k<2;k++){
   let a=0;for(const [y,mask] of W[k?3:0])if(sq[(u*y+v)%p])a|=mask;
   if(![0,51,204,255].includes(a))throw Error("not a parity mask");if(a!==255)z[k].push([p,a]);
  }
 }
 details.push([i,row.t[2],row.t[4].slice(-18),z]);
}
const count=(k,same)=>details.filter(d=>same?d[3][k].reduce((acc,[p,m])=>acc&m,255)!==0:d[3][k].every(([p,m])=>m!==0)).length;
if(String([count(0,true),count(1,true),count(0,false),count(1,false)])!=="2,0,28,4")throw Error("counts");

const p=9137,d=9138,Y=orbit(p),Z=E.map(e=>Y[e%d]);if(Y.length!==d)throw Error("period");
const sq=new Uint8Array(p);for(let j=0;j<p;j++)sq[j*j%p]=1;
const decomp={};
for(const row of rows){const [F,A,C]=[row.F,row.A,row.B].map(BigInt),pb=BigInt(p);
 const u=Number(v_mod(F*A,pb)),v=Number(v_mod(F*C,pb));
 const ys=Z.map(y=>(u*y+v)%p);
 const key=ys.reduce((m,y,i)=>m|(sq[y]<<i),0);
 if(!decomp[key])decomp[key]=[0,[row.i,row.t[2],row.t[4].slice(-18),ys]];
 decomp[key][0]++;
}
if(String(Z)!=="7525,2123,2123,7525"||String([0,6,9,15].map(j=>decomp[j][0]))!=="609,562,551,613")throw Error("split");
~~~

For the lower prime cutoff, loop over 5≤p<9137, skip composites, and check gcd(N,p−χ_p(6)) divides 6. The dyadic bound p+1<65536 makes the dyadic-label comparison automatic in this range.
