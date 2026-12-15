# Exact random-erasure ambiguity for a raw terminal trace bank

[Ramanujan's generalized erasure weights](https://github.com/eliottcassidy2000/math/blob/8bc9b7fae5a9f5d80439660ce4ef82a0b10d6baf/research/ramanujan_gilbreath_terminal_bank_generalized_erasure_weights.md) ask how cheaply an adversary can hide a given number of binary suffix states. Here is the complementary exact distribution for independent erasures, with arbitrary different probabilities at each physical read. It concerns a known, genuinely binary incoming trace. It is not a probability model for prime gaps.

Fold the physical reads by their age residues modulo the dyadic period. For each residue use probability q_i equal to the product of the erasure probabilities of all reads at that residue; the empty product is one. The residue erasure flags are independent because their physical reads are disjoint.

Let R be the dimension of the affine uncertainty, so a consistent surviving report leaves 2^R suffixes. At a leaf set A=1−q_i, B=q_i. During folding, A(z), B(z) are the partial probability generating polynomials for accumulated hidden dimensions, weighted by the events that the effective flag is zero or one. For aligned pairs carrying (A,B),(C,D), recurse by
```
repeated halves:    (AC + AD + BC, BD)
free half:         (AC, AD + BC + zBD).
```
In the free-half branch also reduce L by half the current period. At the final single coordinate the probability generating polynomial of R is A+zB. Its constant term gives exact recovery probability; its value at 2 is the mean list size, which is not 2 raised to the mean dimension.

Proof: the repeated-half branch takes the AND of the flags and adds no hidden dimension. The free-half branch takes OR and adds one bit exactly when both flags are set. This is the deterministic code-subspace identity in Ramanujan's work. Independently combine the two child blocks by multiplying their unnormalized generating polynomials. Keeping both labeled polynomials is essential: a child flag and its already accumulated dimension need not be independent. With ordinary polynomial products this takes O(P²) arithmetic operations; the bound follows by summing the squares of the disjoint subtree sizes over levels.

## Closed form in the first free-half width

Let P=2M, L=M+1, with a common residue erasure probability q. The smaller code consists of the zero and all-ones words. The R hidden bits consist of the number of pairs erased on both sides, plus one if every pair has at least one erased side. Hence
```
E[z^R] = (1-q²+q²z)^M + (z-1)(2q(1-q)+q²z)^M.
```
At width 5, period 8 and q=1/2, exact recovery has probability 65/256 and mean ambiguity dimension is 337/256. The extra "all pairs touched" bit is not independent of the count of double erasures.

## Replay

The integer weights in the following test stand for the numerator of each flag probability under its own normalization. Compare the entire polynomial against independent binary rank elimination over every mask, for 332 finite banks.

```js
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
function mul(a,b){const t=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)t[i+j]+=a[i]*b[j];return t;}
function law(bank,L){
  if(bank.length===1)return add(bank[0][0],L?[0,...bank[0][1]]:bank[0][1]);
  const M=bank.length/2,wide=L>M;
  let sub=Array.from({length:M},(_,i)=>{
    const a=bank[i],b=bank[i+M],g=mul(a[1],b[1]),h=add(mul(a[1],b[0]),mul(a[0],b[1])),k=mul(a[0],b[0]);
    return wide?[k,add(h,[0,...g])]:[add(k,h),g];
  });
  return law(sub,L-(wide?M:0));
}
function direct(P,L,w){
 let cols=Array.from({length:P},(_,i)=>Array.from({length:L},(_,j)=>((P-L+j)&i)===i?1<<j:0).reduce((a,b)=>a|b)), p=Array(L+1).fill(0);
 for(let E=0;E<(1<<P);E++){let b=Array(L).fill(0),rank=0,weight=1;
 for(let i=0;i<P;i++){let f=(E>>i)&1;weight*=w[i][f];if(f)continue;let x=cols[i];
 while(x){let k=31-Math.clz32(x);if(b[k])x^=b[k];else{b[k]=x;rank++;break;}}}
 p[L-rank]+=weight;}
 return p;
}
let checks=0;
for(let P of [1,2,4,8,16])for(let L=1;L<=P;L++)for(let t=0;t<(P===16?2:20);t++){
 let w=Array.from({length:P},(_,i)=>[1+((i*i+3*t+i*t)%3),1+((i+t*i+4*t)%3)]);
 let a=law(w.map(([x,y])=>[[x],[y]]),L),b=direct(P,L,w);
 if(JSON.stringify(a)!==JSON.stringify(b))throw Error([P,L,t,a,b]); checks++;
}
console.log(checks);
```
