# Delayed Rule 30 clocks: a parity ladder gives the half-rate upper bound

Hadamard's [binary clock algebra](https://github.com/eliottcassidy2000/math/commit/501483e3b2dbc41d9e6e47ddd81ee4eade75ba63) excludes 111 and 11011 in the doubling word once the common clock reaches 4. Euler's transducer observation and finite non-saturation test suggest carrying more than one parity through each block.

Let the successive readouts satisfy ΔF_i = F_(i−1) OR F_(i−2), with arbitrary integration constants. Let T_i be the common period through i, starting with constant clocks as in the delayed Rule 30 tower. Then
```
T_i = O(2^(i/2) sqrt(i+1)).
```
This is uniform over center tapes. The stronger local statement is that when the starting period is U=2^m with m≥2, **11(01)^q1 is impossible for every 0≤q≤m**. Thus the forbidden alternating bridge grows with the actual clock. No lower bound matching the exponent 1/2 is asserted.

## Parity transfer

For a binary clock X of period L, say it has zero parity at resolution R (a power of 2 dividing L) when the sum of X on each residue class modulo R in one L-block is even. All calculations below are in F₂.

Let A be the newly doubled clock, antiperiodic under shift L/2, and B the preceding clock, periodic with period dividing L/2. Integrate ΔC=A OR B. Pairing derivative values at distance L/2 gives 1+B, so the derivative has even total parity when B has even parity over the half-block and L/2 is even. In that case C stalls at period dividing L.

There is a finer transfer. Suppose C stalls, 4R divides L and L is divisible by 8. To sum C on t=r mod R in one block, pair successive samples C(r+2jR)+C(r+(2j+1)R). This sums ΔC on the cyclic intervals [r+2jR,r+(2j+1)R), a union of R residue classes modulo 2R. That set is unchanged under shift L/2. Pair the derivative values across the two halves: the contribution on the selected residue classes is the sum of 1+B over its selected residues in the half-block. (Equivalently there are L/4 selected samples in that half, so the constant vanishes.) Therefore if B has zero parity at resolution 2R in one half-block, C has zero parity at resolution R in its full block.

## The ladder after a double pair

Suppose the word begins 11 with starting period U. The first doubled clock B is antiperiodic at U in its 2U-block; the next doubled clock A is antiperiodic at 2U in its 4U-block. The next clock C stalls, as above: the parity of B on its 2U-block is U modulo 2. Further, B has zero parity at each resolution 2R dividing U, since pairing across U leaves U/(2R) per residue. At the very largest resolution 2R=U this number is odd, but in the parity transfer it is summed over R residues, giving R=U/2 even. More directly, the selected interval residues in the half-block are invariant under shift U when 2R divides U; summing B across that shift gives U/2, even for U≥4. Consequently C has zero parity at **all** resolutions R≤U/2.

Now suppose the word keeps alternating after that first stall. Each fresh double makes an antiperiodic clock with the preceding stall as B. The following clock stalls whenever B has zero parity at resolution 1, and the transfer loses at most one dyadic level: from all R≤2^j to all R≤2^(j−1). After the q-th stall (counting the first one after 11), the available resolution is at least 2^(m−q). In particular the double following that stall cannot be followed immediately by another double as long as q≤m. The first stall itself rules out q=0. This proves the family.

## Counting the whole word

Ignore the bounded number of doublings needed to reach U=4, and start the suffix there. Consider successive occurrences of 11. If their inter-start interval contains 00, charge one 00 to that interval; such charges are distinct. Otherwise the substring through the second pair is exactly 11(01)^q1. If the exponent before the first 11 was m, the forbidden-word theorem forces q>m. The exponent before the second 11 is m+q+1≥2m+2, since the inter-start interval has q+1 ones. Thus at each uncharged gap, the exponent plus 2 at least doubles, and is monotone between them. There are only O(log(i+1)) uncharged gaps, in fact at most log₂(i+2)+O(1).

In a binary word, twice the number of ones minus the length equals the number of 11 pairs minus the number of 00 pairs up to an endpoint correction of at most one. The charges bound this by log₂(i+2)+O(1). The initial segment before U=4 has at most two doublings and cannot spoil the upper bound. Exponentiating gives the stated square-root prefactor. The resulting fixed-bank marked clock bound does not constrain the newest labeled star in the same way, or decide whether bare-graph finite peeling is unique.

## Archive draws

* [Lucas parity across metagraph layers](https://github.com/eliottcassidy2000/math/commit/d6ca8d5287b8a7767708b4d6c67a45750ffbb059): keep an entire dyadic residue profile rather than only its total parity.
* [Parity-split Lonely Runner certificates](https://github.com/eliottcassidy2000/math/commit/08a37d60b95c2f44404a96810de7671e2789e117): use a nested phase test and track exactly where a half-shift still preserves the selected residues.
* [Collatz landing multiplicity](https://github.com/eliottcassidy2000/math/commit/a810b9bb4bd2cde7d4dbdac5d82619a6122337aa): distinguish a local obstruction from an orbit-wide count; charge a disjoint gap to the growth of the current exponent. No transfer to Collatz descent is claimed.

## Replay

4,672 antiperiodic seed pairs (all 4,096 at U=4, sampled larger U), 10,496 targeted bridge checks over free constants, and 4,096 recurring-constant actual clock words.

```js
const mask=n=>(1n<<BigInt(n))-1n;
function parity(x,n){for(let k=n/2;k>=1;k/=2)x^=x>>BigInt(k);return Number(x&1n);}
function pref(x,n){for(let k=1;k<n;k*=2)x^=x<<BigInt(k);return x&mask(n);}
function next(a,b,n){
 const z=a|b, w=parity(z,n), N=n*(1+w), ZZ=w?(z|(z<<BigInt(n))):z;
 const f=(pref(ZZ,N)<<1n)&mask(N);
 return [w,f,w?a|(a<<BigInt(n)):a,N];
}
function path(a,b,n,word,at=0,pre=[]){
 if(at===word.length)return pre;
 const [w,f,A,N]=next(a,b,n);
 if(w!==Number(word[at]))return null;
 return path(f,A,N,word,at+1,pre.concat(0))??path(f^mask(N),A,N,word,at+1,pre.concat(1));
}
function neg(x,n){return x|((x^mask(n))<<BigInt(n));}
let cases=0, motifs=0, actual=0;
for(const U of [4,8,16,32]){
 const m=Math.log2(U), B=U===4?4096:192;
 for(let s=0;s<B;s++){
  const r=U===4?s:(Math.imul(2654435761,s)^Math.imul(2246822519,s>>>5))>>>0;
  const ap=BigInt(r)&mask(U),bp=(U===4?BigInt(r)>>4n:BigInt(r)*278571803n)&mask(2*U);
  const a=neg(ap,U), b=neg(bp,2*U), aa=a|(a<<BigInt(2*U));
  if(path(b,aa,4*U,"1"))throw Error("111");
  for(let q=1;q<=m;q++){if(path(b,aa,4*U,"01".repeat(q)+"1"))throw Error([U,q,r]);motifs++;}
  cases++;
 }
}
for(let s=0;s<4096;s++){
 let a=1n,b=0n,L=1,w="",exps=[];
 for(let i=1;i<=21;i++){
  exps.push(Math.log2(L));
  const [w1,f,A,N]=next(a,b,L),bit=(s>>((i-1)%12))&1;
  w+=w1;a=f^(bit?mask(N):0n);b=A;L=N;
 }
 for(let j=0;j<w.length;j++)if(exps[j]>=2)for(let q=0;q<=exps[j];q++)if(w.startsWith("11"+"01".repeat(q)+"1",j))throw Error(w);
 actual++;
}
({cases,motifs,actual});
```
