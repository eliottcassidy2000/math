# One-gap-deficit three-spike fence for cap-ten prime windows

A consecutive-prime window starting at or below **1.99 × 10^23** with exactly three gaps above ten has at most **297 gaps**. This rules out 298 as well as the saturated length 299. It does not prove 297 is attained.

Use [Shannon's cap-ten bound](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md). A length-298 word has four capped arms of lengths 73,74,74,74 in some order. If the short arm is at either end there are three full consecutive arms, already excluded by [Heraclitus's two-spike height fence](https://github.com/eliottcassidy2000/math/blob/6b708fb63c7fadb2865ad36f3d635b0056988ab1/research/heraclitus-gilbreath-saturated-two-spike-wheel-height.md) at the spike heights used below. Reversal reduces the two middle possibilities to (74,73,74,74). Length 299 also contains three full consecutive arms and is already excluded at these heights.

The exact bank contains 154 admissible 73-gap words, with half-spans 222,224,225. Run Shannon's maximal-chain wheel elimination with the lower threshold. An admissible 73-gap word is either a maximal 73-gap chain or obtained by deleting one site in a 74-gap chain; reject any deletion that creates a gap greater than five. This also takes care of endpoint deletions. No earlier truncation or assumption that all words are deletions of the six extremizers is made.

Write an arm shift as the half-length of the arm plus the spike half-gap. Bound the spike by the ordinary gap threshold 116,046,353,300,041,944, two below the two-spike minimum. From a full arm this gives shift cap 58,023,176,650,021,197, so enumerate full-to-full and full-to-short legs by CRT and wheel filtering. Reversing a full-to-short leg of shift x gives a short-to-full leg of shift x−225+span(short), preserving the exact spike size. Join legs at the same arms and test both adjacent triples, then the full four-arm union. There are 22,280,847 CRT representatives, 5,072 surviving forward legs, 22 surviving first triples, and three four-arm candidates that pass both adjacent triples. None passes the full union.

For actual primes, starts through 293 cannot supply even a 73-gap cap-ten arm (the early maximum is 29, checked in the [saturated three-spike replay](https://github.com/eliottcassidy2000/math/blob/c0fbb44113be6fd055ad3d829f819822ccf975ab/research/erdos-gilbreath-saturated-three-spike-wheel-height.md); the early scan below also checks this). Later starts force the wheels. By [Axler, Theorem 4.1](https://arxiv.org/pdf/1703.08032#page=10) and Bertrand at small inputs, the next gap for a start up to 2×10^23 is at most 1.156×10^17, as in the two-spike bound. Starting at or below 1.99×10^23, two such previous gaps and the capped-arm spans leave each successive spike start below 2×10^23. Thus all three spikes fall within the excluded height range. This only trims a finite range of local windows, not the prime-2 wall.

```js
const near=(()=>{const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),A=new Uint8Array(W);
for(let p of P)for(let j=0;j<W;j+=p)A[j]=1;
let R=[];for(let i=0;i<W;i++)if(!A[i])R.push(i);
let br=[];for(let k=0;k<R.length;k++)if((k===R.length-1?W+R[0]:R[k+1])-R[k]>5)br.push(k);
function scan(L){
 let bank=new Map;
 for(let k=0;k<br.length;k++){let i=(br[k]+1)%R.length,j=br[(k+1)%br.length],n=(j-i+R.length)%R.length+1;if(n<=L)continue;
  let S=Array.from({length:n},(_,l)=>{let z=R[(i+l)%R.length];return z<R[i]?z+W-R[i]:z-R[i]});bank.set(S.join(),S);
 }
 let counts=[bank.size];
 for(let p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
  if(!bank.size)break;let next=new Map;
  for(let S of bank.values())for(let r=0;r<p;r++){
   let T=[];function flush(){if(T.length>=L+1){let V=T.map(z=>z-T[0]);next.set(V.join(),V)}T=[]}
   for(let x of S){if(x%p===r)continue;if(T.length&&x-T.at(-1)>5)flush();T.push(x)}flush();
  }
  bank=next;counts.push(bank.size);
 }
 return {counts,bank};
}

const bank=new Set;
for(const S of scan(73).bank.values())for(let j=0;j<S.length;j++){
 const U=S.length===74?S:S.filter((_,i)=>i!==j),G=U.slice(1).map((x,i)=>x-U[i]);
 if(G.length===73&&Math.max(...G)<=5)bank.add(G.join(""));
}
if(bank.size!==154)throw Error("near bank");
return [...bank].sort()})();const base=["32432123454234512435343533421215151354323342454321245334353454515121231321","32451234542345124353435334212151513542123342454321245334353454515121231321","32432123454234512435343533421215154542123342454321245334353454515121231321"];
const W=base.concat(base.map(s=>[...s].reverse().join(""))).concat(near);
const S=W.map(w=>[...w].reduce((a,c)=>[...a,a.at(-1)+Number(c)],[0]));
const prime=n=>{for(let q=2;q*q<=n;q++)if(n%q===0)return false;return n>=2;};
const P=Array.from({length:291},(_,i)=>i+3).filter(prime);
const C=P.map(p=>({b:BigInt(p),full:(1n<<BigInt(p))-1n,A:S.map(s=>Array.from({length:p},(_,x)=>s.reduce((m,y)=>m|1n<<BigInt((y+x)%p),0n)))}));

const cap=58023176650021197n,L=W.map(()=>W.map(()=>[]));let raw=0,kept=0,triples=0,joined=0,valid=0;
for(let i=0;i<6;i++)for(let j=0;j<W.length;j++){
 let a=0n,m=1n,T=[],possible=true;
 for(const {b,A,full} of C){
  const q=A[j].map(v=>(v|A[i][0])!==full),n=q.filter(Boolean).length;
  if(!n){possible=false;break;}
  if(n===1){const r=BigInt(q.indexOf(true));while(a%b!==r)a+=m;m*=b;}
  else if(n<q.length)T.push([b,q,n/q.length]);
 }
 if(!possible)continue;T.sort((a,b)=>a[2]-b[2]);
 for(let x=a<231n?a+m:a;x<=cap;x+=m){raw++;if(T.every(([p,q])=>q[Number(x%p)])){L[i][j].push(x);kept++;}}
 if(j>=6){const rj=W.indexOf([...W[j]].reverse().join(""));L[rj][(i+3)%6]=L[i][j].map(x=>x+BigInt(S[j].at(-1))-225n);}
}
for(let i=0;i<6;i++)for(let j=6;j<W.length;j++)for(let k=0;k<6;k++)for(const x of L[i][j])for(const y of L[j][k]){
 if(!C.every(({b,A,full})=>(A[i][0]|A[j][Number(x%b)]|A[k][Number((x+y)%b)])!==full))continue;
 triples++;
 for(let l=0;l<6;l++)for(const z of L[k][l]){
  if(!C.every(({b,A,full})=>(A[j][0]|A[k][Number(y%b)]|A[l][Number((y+z)%b)])!==full))continue;
  joined++;
  if(C.every(({b,A,full})=>(A[i][0]|A[j][Number(x%b)]|A[k][Number((x+y)%b)]|A[l][Number((x+y+z)%b)])!==full)){
   valid++;if(valid<=2)console.log([i,j,k,l,W[j],String(x),String(y),String(z)]);
  }
 }
}console.log({raw,kept,triples,joined,valid});
if(raw!==22280847||kept!==5072||triples!==22||joined!==3||valid!==0)throw Error("fence");
const ps=Array.from({length:998},(_,i)=>i+2).filter(prime);
for(let i=0;ps[i]<=293;i++){let j=i;while(ps[j+1]-ps[j]<=10)j++;if(j-i>=73)throw Error("early arm");}
```
