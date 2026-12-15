# Two motifs force every residue slot in a mixed Gilbreath collar

**Result on the actual consecutive-prime tape.** Set P=262,144. At any hypothetical first failure of depth d≥27,443,027, each terminal row e=0,1,2,4,8,16,32 has an odd cell in every one of the P named residue slots, except possibly one at the marked endpoint's own residue when the final height is odd. In particular row 32 has at least **262,143 odd cells in distinct residues**, or 262,144 for an even final height. The effective row must have at least P cells, so s≥262,175. No modulus, gap cap, or loss route is assumed. This is a necessary condition for a mixed collar, not a proof of Gilbreath or an exhaustive check of the wall to that depth.

## Replace the rank calculation by a one-column test

Use the [first-failure collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) and the [shared off-borrow direction](https://github.com/eliottcassidy2000/math/blob/7556fcc3a39db0f5b6ad1aca11130f3fdd4f5656/research/gilbreath-terminal-collar-borrow-seam-forced-residue-coverage.md). Let s be the last preceding 1, c=d−s, ε=h mod 2 and e≤s. The pre-failure top word is the Newton polynomial B of degree s, matching b_i for i<d and differing by ε at i=d. The coordinates of its e-th binary difference on the terminal window [c,d−e] are the effective terminal bits: the actual bits with the last toggled by ε. Put n=s−e and write x=i−c=Pq+u, 0≤u<P.

If residue u has no effective 1 there, then all borrow pieces contributing to that column vanish, because each borrow piece is supported only at its own residue. The shared-direction lemma then leaves either zero or binom(q,floor(n/P)) mod 2 for that entire arithmetic progression. Both are impossible on any measured column that contains both substrings 11 and 101. In an odd-degree Lucas word the 1s all have one index parity, so there is no 11. In an even-degree word entries agree in adjacent pairs, so there is no 101. The degree-zero and zero cases also lack at least one word. These assertions are unchanged if q is translated or starts at a negative integer.

The anchor certificate is therefore just this: every residue class modulo P in the *actual row-e parity tape* must show both words in consecutive block indices. No rank assumption is needed. In particular this argument allows e>s provisionally: Δ^eB would be zero everywhere, already contradicting the motifs. In every tested row all 0≤u<P have an effective 1. The rank proof clipped the last e columns to keep each difference inside its block. Here sampling along a progression allows the underlying row-e read to cross a block boundary: its last raw bit is still at index <d by the explicit D check. So clipping is unnecessary. Removing the endpoint correction can only remove occupation at its single residue. Occupation in all P effective slots implies s−e+1≥P.

## Exact prime receipts

For e=0 the check reads the top half-gap parity b directly. For positive e in the list, e is dyadic, so the parity tape in that row at index i is b_i XOR b_(i+e). For each progression discard its first block so the common witness still works when the phase shift from c carries into the next block. D below is one plus the largest zero-based raw index needed.

| P | e=0 | 1 | 2 | 4 | 8 | 16 | 32 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 237,926 | 261,992 | 279,769 | 245,036 | 392,043 | 311,338 | 238,210 |
| 65536 | 4,821,053 | 5,238,258 | 6,389,688 | 6,115,622 | 5,635,923 | 5,704,257 | 6,119,473 |
| 262144 | 24,464,073 | 26,249,196 | 25,480,081 | 23,715,605 | 25,737,259 | 27,173,114 | 27,443,027 |

The single segmented sieve below generates 41,943,072 actual half-gaps, ending at prime 816,337,801. The individual motifs all arrive earlier, as the receipts show. The proof uses only matched consecutive primes in the sieve, not equidistribution. The distinction from the [localized interval rank certificate](https://github.com/eliottcassidy2000/math/blob/551f9f0724acf279808cca8254823b78615b6292/research/gilbreath-terminal-collar-borrow-interval-rank-budget.md) is that a single column can now reject its entire exception family. This makes the certificate scale with the number of sampled gap bits instead of with a dense matrix rank.

```js
function primeBits(N){
 const cap=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
 const small=new Uint8Array(Math.floor(Math.sqrt(cap))+1), ps=[];
 for(let p=3;p<small.length;p+=2)if(!small[p]){ps.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
 const bits=new Uint8Array(N),seg=new Uint8Array(1<<20);
 let i=0,last=3;
 for(let a=5;i<N&&a<=cap;a+=2*seg.length){
  seg.fill(0);const hi=Math.min(cap+1,a+2*seg.length);
  for(const p of ps){if(p*p>=hi)break;let u=Math.max(p*p,Math.ceil(a/p)*p);if(u%2===0)u+=p;for(let j=(u-a)/2;j<seg.length;j+=p)seg[j]=1;}
  for(let j=0,q=a;i<N&&q<hi;j++,q+=2)if(!seg[j]){bits[i++]=((q-last)/2)%2;last=q;}
 }
 if(i!==N)throw ["short",i,N];
 return {bits,last};
}
function motif(bits,P,e){
 const seen=new Uint8Array(P), val=(i)=>e?bits[i]^bits[i+e]:bits[i];
 let todo=P,n=1;
 // Start every phase at block 1; this is a shared fully observed subwindow
 // regardless of whether clipping carries into the next anchor block.
 for(let j=3*P;j+e<bits.length;j++){
  const p=j%P;if(seen[p]===3)continue;
  const c=val(j),b=val(j-P),a=val(j-2*P);
  if(c&&b)seen[p]|=1;
  if(a&&!b&&c)seen[p]|=2;
  if(seen[p]===3)todo--;
  if(!todo)return {P,e,lastIndex:j+e,depth:j+e+1};
 }
 return {P,e,todo};
}
const A=primeBits(160*262144+32);
if(A.last!==816337801)throw Error("prime receipt");
const expect=[[4096,0,237926],[4096,1,261992],[4096,2,279769],[4096,4,245036],[4096,8,392043],[4096,16,311338],[4096,32,238210],[65536,0,4821053],[65536,1,5238258],[65536,2,6389688],[65536,4,6115622],[65536,8,5635923],[65536,16,5704257],[65536,32,6119473],[262144,0,24464073],[262144,1,26249196],[262144,2,25480081],[262144,4,23715605],[262144,8,25737259],[262144,16,27173114],[262144,32,27443027]];
for(const [P,e,D] of expect){
 const z=motif(A.bits,P,e);
 if(z.depth!==D)throw [P,e,D,z];
}
console.log(expect);
```
