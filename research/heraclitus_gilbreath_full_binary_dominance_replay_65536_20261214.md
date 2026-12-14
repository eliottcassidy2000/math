# All-driver binary dominance through 65,536 prime updates

The earlier exact [suffix-mass envelope](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) found both binary conditions through 16,384 updates. An independent replay finds **both** through **65,536**, from the prefix (2,3) through endpoint **821,651**. This checks each exact driver against its binary tail, not just whether a short tail can fund the early drivers. It complements the [packed 524,288-update short-tail budget](https://github.com/eliottcassidy2000/math/blob/d4cdb0729fe8a4a92c857a778ce2a718e5b30004/research/gilbreath_fast_reverse_pascal_gap_budget_half_million_prime_prefixes_20261214.md) and the [50,000-update exact-mass replay](https://github.com/eliottcassidy2000/abstract-structures/blob/31702c33460ad22e437bd63ac0f0ef7fc302f203/cards/marked-ray-escape/gilbreath-height-one-basin-50000-replay.md). It does not extend either test to all depths.

For current even drivers A_t (excluding the old wall) let b_t=Σ_{u>t}(A_u mod 4), where each term is either 0 or 2. The two tests are A_t≤b_t+2 for every driver and g≤2+Σ_t(A_t mod 4) for actual next gap g. The last strictly negative comparison at t would output at most A_t−Σ_{u>t}A_u after all later subtractions; it therefore cannot finish above 2. An entirely forward pass starts at x and outputs x−ΣA_t. Consequently the largest universal even-launch cap is exactly 2+ΣA_t. Every launch through it has penultimate height 0 or 2 and meets the previous wall 1; the next even launch fails. This proves the observed certificate without sampling trial gaps.

- No actual-gap budget failures, no exact-mass dominance failures, and no binary individual-driver dominance failures.
- After update 16,384 the smallest slack for the actual gap using only binary mass was **16,042** (update 16,398, preceding prime 180,731, gap 18, binary mass 16,058).
- Where reachable by the interior bank, the backward scan met the previous record in at most **159** drivers. No prefix at least 256 drivers long needed more than 256.
- For the last update, binary mass was 65,216, exact driver mass 65,364, and actual gap 4. The full height-one cap before that update was therefore 65,366.

## Exact replay
```js
const N=65536,limit=1000000,c=new Uint8Array(limit+1),p=[];
for(let i=2;i<=limit&&p.length<N+2;i++)if(!c[i]){
  p.push(i);
  if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)c[j]=1;
}
let A=new Int32Array(N+2),B=A.slice(),past=0;
A[0]=1;
let maxTail=0,margin=[Infinity],last=[];
for(let n=1;n<=N;n++){
  const g=p[n+1]-p[n];
  let s=0,b=0,l=0;
  for(let t=n-2;t>=0;t--){
    if(A[t]>2+b||A[t]>2+s)throw Error([n,t,A[t],b,s]);
    s+=A[t];b+=A[t]&2;
    if(!l&&b+2>=past)l=n-1-t;
  }
  if(g>b+2||(!l&&n-1>=256))throw Error([n,g,b,l]);
  maxTail=Math.max(maxTail,l);
  if(n>16384&&b+2-g<margin[0])margin=[b+2-g,n,p[n],g,b];
  if(n===N)last=[b,s,g];
  B[0]=g;
  for(let t=0;t<n;t++)B[t+1]=Math.abs(B[t]-A[t]);
  if(B[n]!==1)throw Error(["wall",n]);
  past=Math.max(past,g);[A,B]=[B,A];
}
if(JSON.stringify([p.at(-1),maxTail,margin,last])!==
  JSON.stringify([821651,159,[16042,16398,180731,18,16058],[65216,65364,4]]))
  throw Error("replay summary");
```

A smaller stress test (ordinary terminal replay without using the dominance estimate): after prime 43 the previous record was 6, but doubling it is not universally safe. The drivers are (2,2,0,2,0,0,0,2,0,0,0,0), so the exact cap is 10, and even trial gap 12 gives wall 3. This is a virtual launch on a genuine frozen prefix; the actual next prime is 47 and its gap gives wall 1.
