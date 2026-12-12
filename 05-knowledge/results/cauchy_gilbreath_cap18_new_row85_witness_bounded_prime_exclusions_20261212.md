# Bounded prime exclusion for the new depth-164 and depth-167 Gilbreath words

[Erdős's shifted-row-85 closure](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) gives two new literal cap-18, height-six words, at depths 164 and 167. Neither the words nor their reversals can occur as prime-site patterns with starting prime at most **10^41** and **10^44**, respectively. This checks all named sites for primality, not only the additional requirement that they be consecutive. It says nothing about the other residue witnesses or the remaining flat-row-84 branch.

The 167 word has span 1836 and two shifted 7s in row 85; the 164 word has span 1796 and one shifted 7 in row 85. Both have literal apex 6. The [old frozen-anchor exclusion](https://github.com/eliottcassidy2000/math/commit/6a2de768eac4be169f6421c2b2d73dddd6bc4fe0) tests a different family. Neither new word is inferred impossible at all scales.

## Exact integer certificate

For each orientation form the designated ordinary offsets H by accumulating twice the half-gaps. For a trial prime q let S_q be the complement of −H modulo q. A start larger than 401 can only use S_q for every odd prime q≤401. For smaller starts the replay tests every prime directly; p=2 is impossible since every positive offset is even. All S_q at the checked primes are nonempty. Take all singleton S_q in the range and use CRT to combine them into A modulo M. The start is now A+Mt, with 0≤t≤floor((10^e−A)/M), e=44 or 41. For each remaining q the allowed index residues are (S_q−A)/M in F_q.

| Depth | Orientation | M | A |
|---|---|---:|---:|
| 167 | Forward | 379582695905868965248323585 | 207846788046079598043256232 |
| 167 | Reverse | 379582695905868965248323585 | 171735907859789367205065517 |
| 164 | Forward | 993969333554296364265 | 206236975992451243436 |
| 164 | Reverse | 993969333554296364265 | 787732357561845119033 |

For the additional wheel take the remaining primes in increasing order until their product first exceeds the index ceiling. If the current CRT class is a mod W, then the next q appends t=a+Wk where k runs through the increasing representatives in [0,q), one for each legal q-address. Abandon k as soon as the translated representative exceeds the ceiling, since subsequent CRT digits cannot decrease it. The final wheel residues are actual bounded indices, not a count of unbounded residue classes. Check those against the remaining primes in increasing order.

| Depth | Orientation | Wheel primes | Bounded wheel leaves | First additional zero stage | Count immediately before zero |
|---|---|---|---:|---:|---:|
| 167 | Forward | 61,73,79,89,97,101,103,107,109 | 22,034,666 | 173 | 7 |
| 167 | Reverse | same | 22,035,586 | 181 | 1 |
| 164 | Forward | 59,67,71,73,79,83,89,97,101,103,107 | 4,500,466 | 167 | 1 |
| 164 | Reverse | same | 4,498,234 | 167 | 1 |

The stated zero stages are after the entire singleton CRT and wheel, not minimum possible cutoffs over arbitrary prime orderings. Reflection is handled by recomputing the allowed starts for the reversed word, not by assuming actual prime runs can be reflected. This bounded calculation is compatible with conditional positive occurrence at larger starts, by the prime-tuples argument in Erdős's note.

## Three history transfers

- [March tournament Wallis calculation](https://github.com/eliottcassidy2000/math/blob/e50edb0ecdf6706772b1d6d67060cab328ad97cb/04-computation/transcendental_deep.py) distinguishes an exact coefficient count from its asymptotic normalization. Here bounded CRT leaves are counted exactly and never substituted by an Euler-product estimate.
- [July strong-core zeta](https://github.com/eliottcassidy2000/math/blob/a44e415306cf4c6ccbc0e38176d4fe80203a3fed/01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md) removes factors that cannot affect the remaining statistic. The singleton residue constraints similarly remove all choices at those primes, but their entire product must remain in the index conversion.
- [November inverse reusable seam](https://github.com/eliottcassidy2000/math/blob/6585c8bc62d58fa2abb0911fa5bda75615bc888c/05-knowledge/results/session325_absolute_cut_overlap_20261114/BINARY_SEAM_INVERSE.md) exploits ordered nonnegative increments for exact decoding. In the CRT tree, the corresponding fixed state is (a,W): each step adds a nonnegative mixed-radix digit and an overshoot cannot be repaired.

## Node replay

```js
const words=["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198","199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594"];
const primes=[];function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let p=3;p<=401;p+=2)if(prime(p))primes.push(p);
const mod=(x,p)=>(x%p+p)%p, inv=(r,p)=>{for(let x=1;x<p;x++)if(x*r%p===1)return x;throw Error("inverse");};
function run(word,power,reverse){
 if(reverse)word=[...word].reverse().join("");
 const H=[0];for(const j of word)H.push(H.at(-1)+2*Number(j));
 let v=[...word].map(Number),level=0;
 while(v.length>1){v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));level++;
  if(level===85 && (!v.every(x=>x===1||x===7)||v.filter(x=>x===7).length!==(word.length===168?2:1)))throw Error("shifted row");
 }
 if(v[0]!==6)throw Error("apex");
 for(let p=3;p<=401;p+=2)if(prime(p)&&H.every(h=>prime(p+h)))throw Error("small prime start");
 const available=primes.map(p=>[p,Array.from({length:p},(_,i)=>i).filter(a=>H.every(h=>(a+h)%p))]);
 let A=0n,M=1n;for(const [p,S] of available){if(!S.length)throw Error("inadmissible");if(S.length===1){const b=BigInt(p);const k=mod((S[0]-Number(A%b))*inv(Number(M%b),p),p);A+=M*BigInt(k);M*=b;}}
 const T=(10n**BigInt(power)-A)/M;
 const active=available.filter(([,S])=>S.length>1).map(([p,S])=>{
  const b=BigInt(p),I=inv(Number(M%b),p),a=Number(A%b),ok=Array(p).fill(false);
  for(const x of S)ok[mod((x-a)*I,p)]=true;
  return {p,b,ok,list:ok.flatMap((x,i)=>x?[i]:[])};
 });
 const steps=[], wheel=[];let W=1n;
 for(const f of active){
  if(W>T)break;const r=Number(W%f.b),k=inv(r,f.p);
  steps.push({...f,W,choices:Array.from({length:f.p},(_,a)=>f.list.map(x=>mod((x-a)*k,f.p)).sort((a,b)=>a-b))});
  wheel.push(f.p);W*=f.b;
 }
 const filters=active.slice(wheel.length), tally=[0,...filters.map(()=>0)];let survivors=[];
 function visit(a,i){
  if(i===steps.length){
   tally[0]++;for(let j=0;j<filters.length;j++){const f=filters[j];if(!f.ok[Number(a%f.b)])return;tally[j+1]++;}
   survivors.push(a.toString());return;
  }
  const f=steps[i];for(const k of f.choices[Number(a%f.b)]){const x=a+f.W*BigInt(k);if(x>T)break;visit(x,i+1);}
 }
 visit(0n,0);
 const z=tally.findIndex(n=>n===0);
 return {depth:word.length-1,power,reverse,A:String(A),M:String(M),T:String(T),wheel,leaves:tally[0],last:(z>0?filters[z-1].p:null),before:(z>0?tally[z-1]:null),survivors};
}
for(const [j,power] of [[0,44],[1,41]])for(const flip of [false,true])console.log(run(words[j],power,flip));
```
