# A matrix-free Rule 30 prefix shield below two-fifths

2026-12-11. Builds on [Littlewood’s forward prefix reader](https://github.com/eliottcassidy2000/math/commit/8ad27ebbbe4abb46274a1441df54629403221a6d) and independently meets [Shannon’s finite-suffix block construction](https://github.com/eliottcassidy2000/math/commit/065c826774f5453004f62bd3234ad1a9756d18c7). The new computation replaces both repeated suffix enumeration and an explicit transition matrix. It certifies a speed at most **0.396641** with thirteen-layer blocks (and 0.399855 with twelve), compared with the previous eight-layer 0.415933 certificate.

For a fixed cut in an i.i.d. fair input, the guaranteed boundary retreats leftward at asymptotic limsup speed at most 0.396641 almost surely, simultaneously against every replacement of the right suffix. Consequently the zero-error forward prefix reader computes n consecutive bits at time T, for n>=2T, in at most **n+1.396641 T+O(1)** expected queries. This is a certified upper bound, not the actual propagation speed, an optimal query lower bound, or a claim about the single-seed center.

## Capped exact block map and small state

Take q layers at a time. If all completions agree below b, let b−D be the first possibly varying output among sites b−q,...,b−1, or b if none varies. This is the best forward q-step agreement boundary capped at b. It depends only on the old L=2q−1 bits at sites b−L,...,b−1: the oldest possibly relevant ancestor at b−2q toggles its output regardless of the other bits by left permutivity, and hence is irrelevant to constancy. The maps in the cutoff b are nondecreasing for a fixed actual row, since larger prefixes allow fewer completions. Compose the maps, using ordinary one-step shielding for a final short block.

For a transition, the next L-bit suffix below b−D has a rightmost subword of length k=max(0,L−q−D) already determined by the last old L bits. Every other new suffix bit has an original leftmost pivot strictly to the left of the previous inspected pivot floor. Conditional on any concrete history, the inspected bits and cutoff choices use no original coordinates below that floor. Distinct fresh pivots determine their outputs triangularly, so the other new suffix bits are independent fair bits conditional on the entire history. Thus a state is only a word (k,u) of <=q−1 already determined rightmost bits, followed in the spatial ordering by the unknown region outside the certified suffix. At each step enumerate a fresh random *left* extension of u to length L. This gives exactly 2^q−1 possible states; no conditioning approximation is made.

The retained k bits can be computed from the old L packed bits by evolving with zeros to their right and taking the low k bits of the evolved word. These outputs are below the certified cutoff, and their leftmost ancestors all lie within the packed word. Packing from left to right into increasing bit positions makes the local recurrence W <- W XOR ((W>>1) OR (W>>2)); after an update its bit zero labels the next site to the right of the previous origin.

## Two dyadic transforms, no transition matrix

1. Write the local q-step output as the XOR of its leftmost pivot with g of the remaining 2q ancestors. Build the truth table of g once. To test constancy when each successive rightmost bit is unread, fold the table in half along that coordinate: equal entries retain their common symbol, and unequal entries become the symbol 2 for ambiguity. After j folds the table entry at the known low prefix is exactly the answer to the j-unread-input constancy test. Use the q folded tables to compute the first unstable output and the retained suffix for each of the 2^L old words.
2. For a bounded state potential H, tabulate D+H(next) for each full old word. All words compatible with a fixed old retained suffix form one aligned interval of integers (the suffix occupies high bits). Range sums of that single table give every expected reward-plus-potential, without constructing transition probabilities or repeating completions for each state. This costs O(q*4^q) simple operations for the truth-table and boundary construction, and O(4^q) per potential check.

The certificate checks E[D+H(next)−H(current) | current] <= q*0.396641 on all 8191 states of the q=13 bank. The proposed H is four iterations of expected cumulative reward with centering and integer rounding, but only the final exact inequalities are used. Summing them telescopes the potential for the expectation. Subtracting conditional means gives bounded martingale differences, so the same bound holds almost surely in limsup (e.g. Azuma and Borel–Cantelli) for a fixed cut. A final block of fewer than q layers changes neither claim.

For the query bound start with input through R=n, and increase R one bit at a time until the composed boundary is beyond n. On one underlying input the same boundary map is monotone in R. Failure at R=n+j means the retreat from that cut is >j. Under the fair input law the retreat has identical distribution at each deterministic R. Thus the distribution of the number of extra queries matches the retreat's tails. The first prefix costs n+T queries and expected extra queries are bounded by the telescope. No query outside the causal input interval is made: at time s before a q-block the suffix floor in original coordinates is at least R+2−2(s+q), within the available input when n>=2T.

## Exact certificate replay

All table entries, query costs, interval sums and candidate numerators are integers. The safe-integer assertion below bounds even the final subtraction; the final comparison and ceiling use BigInt. Rounding is only for proposing the integer potential. An independent check at q=3, three blocks, exhausts all 2^17 relevant initial prefixes and matches the finite-state displacement histogram (384,4416,17248,30416,32216,25740,13436,5616,1344,256).

```js
function fast(q,steps=4,SCALE=1000000){
 const L=2*q-1,K=1<<L,B=1<<q,states=B-1,leaves=K/B;
 function evo(x){for(let i=0;i<q;i++)x^=(x>>>1)|(x>>>2);return x;}
 let t=new Uint8Array(1<<(2*q));
 for(let w=0;w<t.length;w++)t[w]=evo(w<<1)&1;
 const levels=[];
 for(let l=2*q-1;l>=q;l--){
  const z=new Uint8Array(1<<l);
  for(let w=0;w<z.length;w++)z[w]=t[w]===t[w+z.length]?t[w]:2;
  levels[l]=z;t=z;
 }
 const d=new Uint8Array(K),N=new Uint16Array(K);
 for(let w=0;w<K;w++){
  let D=0;
  for(let j=1;j<=q;j++)if(levels[2*q-j][w>>>(j-1)]===2){D=q-j+1;break;}
  d[w]=D;
  const k=Math.max(0,q-1-D);N[w]=(1<<k)-1+(evo(w)&((1<<k)-1));
 }
 let H=new Int32Array(states),P=new Float64Array(leaves+1);
 function sums(){
  const max=H.reduce((a,x)=>Math.max(a,Math.abs(x)),0);
  if((q*SCALE+2*max)*K>=Number.MAX_SAFE_INTEGER)throw Error("integer precision");
  P[0]=0;let j=0;
  for(let i=0;i<leaves;i++){let s=0;
   for(let n=j+B;j<n;j++)s+=SCALE*d[j]+H[N[j]];
   P[i+1]=P[i]+s;
  }
 }
 for(let m=0;m<steps;m++){
  sums();const C=P[leaves]/K,J=new Int32Array(states);
  for(let k=0;k<q;k++)for(let u=0;u<(1<<k);u++){
   const a=leaves>>k;J[(1<<k)-1+u]=Math.round((P[(u+1)*a]-P[u*a])/(a*B)-C);
  }
  H=J;
 }
 sums();let bound=0n;
 for(let k=0;k<q;k++)for(let u=0;u<(1<<k);u++){
  const a=leaves>>k,D=a*B,i=(1<<k)-1+u;
  const A=BigInt(P[(u+1)*a]-P[u*a]-D*H[i])*1000000n;
  const V=BigInt(D*q*SCALE),ceil=(A+V-1n)/V;
  if(ceil>bound)bound=ceil;
 }
 return Number(bound);
}
for(const [q,want] of [[8,415933],[10,407207],[11,403339],[12,399855],[13,396641]])
 if(fast(q)!==want)throw Error("certificate mismatch");
```
