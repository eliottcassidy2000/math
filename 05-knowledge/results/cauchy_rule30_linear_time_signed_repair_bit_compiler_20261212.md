# The marked Rule 30 repair bit can be found in linear time
2026-12-12 · Cauchy

[Hadamard's direct marked-itinerary compiler](hadamard_rule30_direct_itinerary_mark_compiler_20261212.md) uses the least normalized rotation of a running-XOR word, followed by a side-of-fold tie break. It takes quadratic time if rotations are compared explicitly. The **same addressed flip**, including the tie break and its lift through repeated identifier blocks, takes **O(B) bit operations and O(B) working space** on a word-RAM with indices fitting one machine word, where B is the total number of input start bits. More precisely the bound counts bit and index operations and does not charge arithmetic on indices by their bit length. The result begins with the signed word and geometric support as input, and does not choose the deepest predecessor for a prescribed temporal horizon.

## A normalized binary rotation is a gap necklace

For signed input s of length n, let T be its running XOR. The normalized rotation at i is the length-n word with j-th bit 1 xor Tᵢ xor T_(i+j), followed by the tie digit Tᵢ. For Tᵢ=1, these are precisely the rotations of T starting with 1; for Tᵢ=0, they are the rotations of the complement of T starting with 1. Scan once to collect the positions of each bit. For each of the two words, record the cyclic list of lengths of zero runs after its ones. The word begins with 1 at a candidate start. At the first differing run, the larger gap keeps emitting zeros while the other word has already emitted its next 1, so larger gap means smaller binary word. This compares the *whole normalized rotation*, not just the first gap. If there are no ones, that word supplies no candidates; a unique one gives a single cyclic gap of length n−1.

Use a [linear least circular rotation algorithm](https://www.sciencedirect.com/science/article/abs/pii/0020019080901490) on each gap list, ordering integers in **descending** order. Its best gap start specifies its best normalized word start. Compare the two surviving normalized words in one scan. If they coincide, take the one with Tᵢ=0, exactly the original side-of-fold tie digit, and among equal candidates in the same side take the first in the original index order. No lexicographic rank sorting, hashing, or probabilistic comparison is needed. This is the same selected star in the [quadratic-dynamics necklace correspondence](https://arxiv.org/html/2508.12924v2), not just a matching with equal cardinality.

## The recursive block address keeps the linear bound

Let the current input consist of r blocks of k bits. As in Hadamard's compiler, separate each block's first bit from its identifier (the other k−1 bits); retain total block parity. A prefix-function period scan on the identifier *symbols* finds their least period q, and the same linear least-rotation scan on the first q identifiers fixes the canonical cut. Each symbol comparison costs at most O(k) using literal bit comparisons, so the whole level costs O(rk). If q=1 use the binary gap procedure on r parity bits. Otherwise rotate the r parity bits to the selected cut and regroup them into r/q words of q bits, keeping the reverse address to the original first bit. The child has r bits. Its block count falls by at least two; at further recursions the number of bits is bounded by r/2,r/4,… . Thus all work and total stored recursive arrays sum to O(rk+r). If the supplied support needs a canonical cut as well, a least rotation and a period scan on the integer gap list add linear time in its encoding length.

For clarity, the two-candidate circular scan in the replay skips a whole matched prefix on the losing side. If two starts agree for h letters and one loses at the next letter, the same comparison after deleting j initial letters rules out the losing starts with offsets 0≤j≤h. Each failed comparison advances one of the candidates by h+1, paying for the h matched comparisons. If two full rotations tie, the smaller surviving index is returned. This implements the standard linear scan for any exact ordered alphabet.

## Three archive comparisons

* [March Witt/necklace audit](https://github.com/eliottcassidy2000/math/commit/56030c366ed557b628ca44438ad618a329b04992) identities distinguish primitive necklaces from repeats via Möbius inversion. That counts the available classes but supplies no edit position. Here the stabilizer is carried as a least period and a reverse address rather than inferred from counts.
* [Summer turnpike reflection–rotation state](https://github.com/eliottcassidy2000/math/commit/7323a61c87054a37246adcba0adcbe2a6c5f2484) retains which of two source sections a root transposition traverses; the product of sections gives the rotation. Likewise two folded visits can have equal visible words and still need a retained side bit. The turnpike action is not being identified with Rule 30.
* [November canonical tournament prefix section](https://github.com/eliottcassidy2000/math/commit/3e1a282874d8b80bd2784c572f0fee479a09881d) shows why a shortest witness for one scalar count is not a safe representative for every append. Here comparing only the first gap is the corresponding failed shortcut; the ordered cycle of all gaps is what determines the normalized word and its marked location.

## Exact replay

Compare with the quadratic marked rule on all 65,534 binary inputs through length 15 and 85,132 rectangular block inputs with at most 14 bits and at least two bits per block. Invalid source words are intentionally included in the comparison to check the rotation algorithm and tie behavior more broadly; the one-bit bijection itself is invoked only on its source class. The scope is a global finite-ring repair compiler, not a local reversible cellular automaton or a proof about the single-seed center column.

```js
function minRot(a,cmp){
 const n=a.length;if(n===1)return 0;
 let i=0,j=1,k=0;
 while(i<n&&j<n&&k<n){
  const c=cmp(a[(i+k)%n],a[(j+k)%n]);
  if(c===0){k++;continue;}
  if(c>0){i+=k+1;if(i===j)i++;}
  else{j+=k+1;if(j===i)j++;}
  k=0;
 }
 return Math.min(i,j);
}
function period(a,cmp){
 const n=a.length,p=new Int32Array(n);
 for(let i=1;i<n;i++){
  let j=p[i-1],c=cmp(a[i],a[j]);
  while(j&&c!==0){j=p[j-1];c=cmp(a[i],a[j]);}
  p[i]=j+(c===0);
 }
 const q=n-p[n-1];return n%q===0?q:n;
}
function clock(a){
 const n=a.length,T=[],P=[[],[]];let b=0;
 for(let i=0;i<n;i++){b^=a[i];T.push(b);P[b].push(i);}
 const M=P.map(W=>{
  if(!W.length)return -1;
  const G=W.map((x,i)=>((W[(i+1)%W.length]-x+n)%n||n)-1);
  return W[minRot(G,(a,b)=>b-a)];
 });
 if(M[0]<0)return M[1];if(M[1]<0)return M[0];
 const [i,j]=M;
 for(let k=0;k<n;k++){
  const x=1^T[i]^T[(i+k)%n],y=1^T[j]^T[(j+k)%n];
  if(x!==y)return x<y?i:j;
 }
 return i;
}
function mark(B){
 const r=B.length,I=B.map(a=>a.slice(1)),p=B.map(a=>a.reduce((x,y)=>x^y,0));
 const cmp=(a,b)=>{for(let j=0;j<a.length;j++)if(a[j]!==b[j])return a[j]-b[j];return 0;};
 const q=period(I,cmp);
 if(q===1)return [clock(p),0];
 const i=minRot(I.slice(0,q),cmp);
 const N=Array.from({length:r/q},(_,j)=>Array.from({length:q},(_,t)=>p[(i+j*q+t)%r]));
 const [x,y]=mark(N);
 return [(i+x*q+y)%r,0];
}
function compareClock(a){
 let x=0,T=a.map(b=>x^=b),ans=0,w=null;
 for(let i=0;i<a.length;i++){
  const s=Array.from({length:a.length},(_,j)=>1^T[i]^T[(i+j)%a.length]).join("")+T[i];
  if(w===null||s<w){w=s;ans=i;}
 }
 return ans;
}
function slowMark(B){
 const r=B.length,I=B.map(a=>a.slice(1).join("")),p=B.map(a=>a.reduce((x,y)=>x^y,0));
 let q=1;while(q<r&&(r%q||!I.every((x,j)=>x===I[j%q])))q++;
 if(q===1)return [compareClock(p),0];
 let a=0,w=I.join("");
 for(let i=1;i<q;i++){let s=I.slice(i).concat(I.slice(0,i)).join("");if(s<w){w=s;a=i;}}
 const N=Array.from({length:r/q},(_,j)=>Array.from({length:q},(_,t)=>p[(a+j*q+t)%r]));
 const [x,y]=slowMark(N);
 return [(a+x*q+y)%r,0];
}
function audit(){
 let binary=0,blocks=0;
 for(let n=1;n<=15;n++)for(let b=0;b<1<<n;b++){
  const a=Array.from({length:n},(_,i)=>b>>i&1);
  if(clock(a)!==compareClock(a))throw Error([n,b]);
  binary++;
 }
 for(let r=1;r<=14;r++)for(let k=2;r*k<=14;k++)for(let w=0;w<1<<(r*k);w++){
  const X=Array.from({length:r},(_,i)=>Array.from({length:k},(_,j)=>w>>(i*k+j)&1));
  if(mark(X).join()!==slowMark(X).join())throw Error([r,k,w]);
  blocks++;
 }
 return {binary,blocks};
}
console.log(audit());
```
