# The joint cap-ten/cap-twelve fence

[Euler's cap-twelve extremal bank](https://github.com/eliottcassidy2000/math/blob/1e04ee018f772adc5122b5f668ee1653632d70a7/research/euler-gilbreath-cap-twelve-exact-164-wheel-fence.md) bounds the total length. A second constraint holds simultaneously: a run with ordinary gaps at most 12 contains at most **144 gaps at most 10**. In the admissible model equality occurs only in eight 164-gap words: exactly 20 other gaps, each equal to 12. The exact minimum numbers of twelves at lengths 145–164 are

    14,14,15,15,16,16,17,18,19,19,19,20,20,20,20,20,20,20,20,20.

The eight words are precisely the minimum-twelve cases among Euler's 32 extremizers. Every actual odd-prime window with b gaps above 12 has at most 144(b+1) gaps at most 10, in addition to the independent total-length bound 165b+164. Euler's early-start check disposes of starts at or below 166 (their capped runs have length at most 31). These bounds are simultaneously sharp for admissible words by CRT repetition of one of the eight arms, not asserted sharp on observed primes.

## Why the weighted wheel search works

Normalize to half gaps, max 6. The second score counts edges strictly below 6. **Filling missing marks inside a capped gap never decreases this score**, and strictly increases it whenever any mark was inserted: splitting a length-6 gap creates only shorter edges, and splitting an edge shorter than 6 increases their number. The total length also increases. Choose the wheel residue omitted by the nominated word, retain the full maximal chain containing its marks, and repeat. If a full chain already omits a residue at the next prime, keep it intact: it dominates all deletions for these two lower-threshold tests, and all later subsets retain its missing residue. If it occupies all residues, delete one residue class and split at breaks over cap as usual. This proves that the saturated-chain search is sufficient even though an actual prime window can omit a wheel survivor.

For minimizing the count of sixes at a fixed length n≥145, filling can only decrease that count on the old interval, and taking any n consecutive edges in that interval can only decrease it further. Conversely every contiguous slice of an all-wheel chain is admissible, giving exact witness counts. Run this with a length filter n≥145 but without a score filter. With the score filter 145 instead, the bank sizes starting at the 19-wheel are 28,16,10,8,4,2,2,2,2,2,0 through 61. At score filter 144 exactly eight terminal chains remain, all length 164 and both edge gaps strictly below cap. Any internal deletion or shortening therefore loses score, proving the equality classification.

This is a Ferrers filling rule with *two* monotone scores, a prime-wheel hierarchy of named screens, and a marked seam budget rather than an independent per-gap cap. A large gap consumes a separator, while a 12 consumes a different resource; collapsing them into one binary orange class misses the joint fence.

## Same hidden three-spike apex at the smallest warm-gap budget

Replace each of the four arms in [Euler's depth-658 splice](https://github.com/eliottcassidy2000/math/blob/af4ab2f2e270adb1c38d45cf31a22605615efba4/research/euler-gilbreath-cap-twelve-hidden-spike-depth-658.md) by the same cheapest arm below. This attains the joint fence: 576 gaps at most 10, 80 gaps of 12, and three larger joins. With the same directions (1,12,12), all seven proper subsets have zero apex slope, while the full apex is **2H−511409731784** for H≥870889916090. The affine cutoff is exact for that compiled whole triangle: after orienting each affine output by its leading slope, only negative intercepts require a cutoff and the maximum of their zero crossings rounded up is necessary and sufficient. This is a chart bound, not a statement that its smallest H satisfies the separate CRT requirement. As in Euler's splice, use arbitrarily large multiples of the wheel product for admissibility; held join spacings can be fixed at large multiples in the proper-subset tests, which does not change any slope.

The result tells us joint frequency bounds still permit a genuine three-source interaction in the admissible relaxation. It also says what a consecutive-prime proof must add: some constraint on the locations or heights of those joins, rather than only on the number of 12s.

## Replay

The weighted score filter may be added to the two bank insertions in the first run for the short proof of the 144 bound, as described above.

```js
const result=(()=>{const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),A=new Uint8Array(W);
for(let p of P)for(let j=0;j<W;j+=p)A[j]=1;
let R=[];for(let i=0;i<W;i++)if(!A[i])R.push(i);
let br=[];for(let k=0;k<R.length;k++)if((k===R.length-1?W+R[0]:R[k+1])-R[k]>6)br.push(k);
function scan(L){
 let bank=new Map;
 for(let k=0;k<br.length;k++){let i=(br[k]+1)%R.length,j=br[(k+1)%br.length],n=(j-i+R.length)%R.length+1;if(n<=L)continue;
  let S=Array.from({length:n},(_,l)=>{let z=R[(i+l)%R.length];return z<R[i]?z+W-R[i]:z-R[i]});bank.set(S.join(),S);
 }
 let counts=[bank.size];
 for(let p of plist.filter(p=>p>19&&p<=214)){
  if(!bank.size)break;let next=new Map;
  for(let S of bank.values()){if(new Set(S.map(x=>x%p)).size<p){next.set(S.join(),S);continue;} const SR=S.map(x=>x%p), C=new Uint16Array(p); for(const v of SR)C[v]++; for(let r=0;r<p;r++){
   if(S.length-C[r]<L+1)continue;
   let T=[];function flush(){if(T.length>=L+1){let V=T.map(z=>z-T[0]);next.set(V.join(),V)}T=[]}
   for(let i=0;i<S.length;i++){let x=S[i];if(SR[i]===r)continue;if(T.length&&x-T.at(-1)>6)flush();T.push(x)}flush();
  }
 } bank=next;counts.push(bank.size);
 }
 return {counts,bank};
}

const plist=[];for(let p=2;p<=214;p++)if(plist.every(q=>p%q))plist.push(p);

const L=145, AA=scan(L), mins=new Array(165).fill(1000), wit={};for(const S of AA.bank.values()){let q=[0];for(let i=1;i<S.length;i++)q[i]=q[i-1]+(S[i]-S[i-1]===6);for(let t=L;t<S.length;t++)for(let i=t;i<S.length;i++){let v=q[i]-q[i-t];if(v<mins[t]){mins[t]=v;wit[t]=S.slice(i-t,i+1).map(x=>x-S[i-t]);}}}
return {bank:AA.bank.size,counts:AA.counts,mins:mins.slice(L),wit}
})();
console.log(result.mins);
console.log((()=>{const W=[..."21212432364332435151515315364213543365334332124351653124512343623421216326345156121561323615451354534353343531621651212432645634213653124636512156631332613215343212"].map(Number), span=BigInt(W.reduce((a,b)=>a+b,0));function go(D){let a=Array.from({length:4},(_,i)=>[...W.map(v=>[0n,BigInt(v)]),...(i<3?[[BigInt(D[i]),-span]]:[])]).flat(),H=0n;while(a.length>1)a=a.slice(1).map(([s,b],i)=>{let [t,c]=a[i],u=s-t,v=b-c;if(u<0n||u===0n&&v<0n){u=-u;v=-v;}if(u>0n&&v<0n){let q=(-v+u-1n)/u;if(q>H)H=q;}return [u,v]});return [...a[0],H].map(String)}
for(let j=0;j<7;j++)if(go([1,12,12].map((x,i)=>j>>i&1?x:0))[0]!=="0")throw Error("proper");
if(W.length!==164||W.filter(x=>x===6).length!==20||go([1,12,12]).join()!=="2,-511409731784,870889916090")throw Error("full");return go([1,12,12]);})());
```
