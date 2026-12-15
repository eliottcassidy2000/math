# Single-column prime selectors give an early straight and bent toll test

The [two-bank straight toll bound](https://github.com/eliottcassidy2000/math/blob/c5042e961c0190ef02d395ccbaeb78ce090c32d8/research/gilbreath-straight-rail-prime-anchor-newton-block-tolls.md) can be obtained much sooner with a narrow bank and a wide radix: width one, radix L. This pays for single Newton coefficients in all L age residues, rather than paying for many rank directions in just a few age residues. It also imposes a separate near-edge restriction for routes with arbitrarily many turns.

## All-phase receipt and the straight case

The certificate checks that for each 0≤c<L and each physical residue u modulo L, some raw output of age c and position u modulo L is odd, with every raw input index strictly before the listed cutoff. These are actual consecutive odd-prime half-gaps, not model bits. One needs only existence of a 1, not the 11/101 pair of motifs.

For a hypothetical late failure let B be the marked degree-s terminal Newton polynomial. At age zero, write its coefficients a_i in the spatial origin and orientation of the rail's sibling tape. In a selected phase (x=Lv), the critical read is Δ^c B(x). By Lucas its value is a combination only of coefficients with i=c mod L: the lower digit of the binomial at x is zero. This is true at either orientation; reversal translates the sampled physical age-c start by c and the phase certificate covers every translation. Since each read is nonzero somewhere in its phase, at least one coefficient in every age residue is nonzero. A straight route through the whole terminal triangle reads every coefficient except the last, up to the one genuine parity correction. It must therefore pay at least L−2 integer units. In particular L=16,384 gives **16,382** at depth **499,110**, rather than a smaller bound at a later cutoff.

## Bent near-edge test via pulse support

For any route put x=0 at the nearer collar edge, so its raw position is w and its positions monotonically decrease to 0. Use the [moving Newton coefficients](https://github.com/eliottcassidy2000/math/commit/da0a0b60b4c7fcd9f177d86325170d13f9e17e5c) of the **actual** terminal interpolation and [compress each fixed-position odd interval](https://github.com/eliottcassidy2000/math/commit/43aa9a2757f27bd0ed98de3bdc26a44f2e0898ac) to two binomial pulses. For a pulse binom(x−v,i), its c-th difference is binom(x−v,i−c) or zero if c>i. On phase u it can contribute only for those c with (i−c mod L) a submask of (u−v mod L). Thus it can contribute to at most g(u−v)=2^popcount(u−v mod L) of the L tests that must be nonzero. This counts support of a single pulse even when many turns create arbitrary cancellations.

Take u=w+1, for w+1<L. Every run at a fixed position l has at most two baseline pulses at v=l+1, with extra pulses at most its count of odd tolls. Shifting odd tolls contribute single pulses at v=l. The terminal coefficient contributes at most η marked pulses. Replacing the actual interpolation by the corrected B costs one extra pulse when ε=1, not a rewrite of all route parities: the exceptional endpoint basis vector is binom(x,s) in the forward orientation and binom(x−1,s) in the reflected orientation. Both displacements are within the same reserved low window. There is at most one fixed-position run per l. Hence, with A(w)=Σ_(0≤l≤w) 2^popcount(l) and M(w)=2^floor(log2(w+2)),
```
L ≤ 2 A(w) + (m+η+ε) M(w),
```
where m counts odd tolls up to the marked parent, excluding the compulsory final wall payment. For three units total loss m≤2 and η+ε=1. At L=16,384 a route must therefore start at least **317 columns from both edges**. This also applies when the route turns; it is an earlier-depth companion, not a numerical improvement over Gauss's large-depth near-edge result.

In the same prime sample, among the first 786,432 half-gaps (through prime 11,973,509), the maximum half-gap is 77, attained at 4,652,353→4,652,507. Hence a straight route from any origin in this verified prefix to the terminal apex of **any** hypothetical failure at depth at least 499,110 is excluded. This is not a uniform bound on raw gaps or a conclusion about a source outside the verified prefix.

Three archived moves: [Plotkin digit degree](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f), [the dyadic local-edits observation bound](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e), and [Ferrers marked splitting lines](https://github.com/eliottcassidy2000/math/commit/ae4e2ec9af10d3b81e886074413d53d1af2cfe88) motivate the submask capacity of an individual pulse and paying only for its fixed, named position. The results use exact prime inputs and do not assume gap independence.

## Prime replay

With L=4,096 the cutoff is 135,599 (last age 735). With L=16,384 it is 499,110 (last age 6,156). With L=32,768 it is **1,011,490** (last age 16,842); the straight loss floor is **32,766**, the three-unit origin exclusion is **485 columns** at either edge, and the verified 1,572,864-gap prefix through prime 25,117,241 has maximal half-gap 105 (20,831,323 to 20,831,533). Each row updates in place from left to right, so the next 32-bit word is still untouched when it supplies the carry bit across that word boundary. An OR ledger across aligned blocks stops when every phase has given one odd output. The raw cutoff adds the age to the index of that output, and adds one to convert a zero-based last index into a prefix length.

```js
function onset(L,blocks=48) {
 const N=L*blocks,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
 const m=new Uint32Array((X>>>6)+1),bits=new Uint32Array((N>>>5)+1);
 for(let p=3;p*p<=X;p+=2)if(!(m[p>>6]&(1<<((p>>1)&31))))for(let u=p*p;u<=X;u+=2*p)m[u>>6]|=1<<((u>>1)&31);
 let prev=3,k=0,maxHalf=0,record=[];
 for(let p=5;p<=X&&k<N;p+=2)if(!(m[p>>6]&(1<<((p>>1)&31)))){const h=(p-prev)>>1;if(h>maxHalf){maxHalf=h;record=[h,prev,p,k+1];}if(h&1)bits[k>>5]|=1<<(k&31);k++;prev=p;}
 if(k!==N)throw Error("short prime tape");
 const W=L>>>5,seen=new Uint32Array(W);let best=[0,0,0];
 for(let e=0;e<L;e++){
  seen.fill(0);let left=W;const lim=N-e;
  for(let i=0;i<Math.ceil(lim/32);i++){
   const j=i&(W-1),z=seen[j];if(z===0xffffffff)continue;
   let v=bits[i];if(32*i+32>lim)v&=0xffffffff>>>(32-(lim-32*i));
   const up=(z|v)>>>0;
   if(up===0xffffffff&&! --left){
    const pos=32*i+31-Math.clz32((~z)&v),D=pos+e+1;
    if(D>best[0])best=[D,e,pos];
    break;
   }
   seen[j]=up;
  }
  if(left)throw [L,e,left];
  for(let i=0;i<Math.ceil((lim-1)/32);i++)bits[i]^=(bits[i]>>>1)|(bits[i+1]<<31);
 }
 return [L,N,prev,best,record];
}
for(const L of [4096,16384,32768])console.log(onset(L));
```
