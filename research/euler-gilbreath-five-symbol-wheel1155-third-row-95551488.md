# Sharp third-row fiber on wheel 1155: 95,551,488

Apply the [third-row wheel-105 transfer](https://github.com/eliottcassidy2000/math/blob/e83c509aa6b64725bf7a5f6d364855660dfb2177/research/gilbreath-five-symbol-wheel105-sharp-third-row-clock-29.md) to the wheel through 11. Keep the first three raw gaps, the observed third difference row, the total half-gap span, and the final three-entry **right difference register**. The exact maximum is **95,551,488**, which is exactly **81 times** the [marked second-row maximum](https://github.com/eliottcassidy2000/math/blob/0b51ce4daf8984fad3eb98c4a78b14613402f31b/research/euler-gilbreath-five-symbol-wheel1155-second-row-1179648.md).

A maximizing 176-gap fiber starts at residue 527 with gaps (1,2,4), putting it at the state (541,4,2,1); it ends at (622,4,1,1). The last 173 gaps spend 618, so the full span is **625**, exactly the same start, endpoint residue and full span as the second-row maximum. The two finite maxima have different prescribed difference labels and different boundary registers; it is not asserted that the second-row maximizing fiber is contained in this one or that the factor 81 has already been identified with four independent ternary choices.

Use the 2,060 wheel-realizable states recording the current residue and three right-edge entries. Read one third-row symbol at a time. Positive linear transfer permits componentwise pruning of count vectors, initially one vector per possible initial state. The maximum of a retained coordinate bounds the true fiber even before the span is pinned. Since the wheel-1155 residue digraph has no 268-gap word, the sweep terminates. For the witness, pin the span by tracking the last gap as an additive increment, and check the whole maximum at one total. This is a finite statement about wheel-admissible words, not actual prime realizations.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,3),N=S.length,B=Array.from({length:N},(_,i)=>1n<<BigInt(i));


function sparse(v){
  let nz=[],mask=0n,sum=0,key="";
  for(let i=0;i<N;i++)if(v[i]){nz.push(i);mask|=B[i];sum+=v[i];key+=i+":"+v[i]+",";}
  return {v,nz,mask,sum,key};
}
let A=S.map((_,i)=>sparse(S.map((_,j)=>+(j===i)))),best=0,first=0,tot=0;
for(let n=1;A.length&&n<=268;n++){
 const M=new Map();
 for(let x of A)for(let d=0;d<5;d++){
  const v=new Float64Array(N);for(let i of x.nz)for(let j of T[i][d])v[j]+=x.v[i];
  const z=sparse(v);if(z.nz.length)M.set(z.key,z);
 }
 const C=[...M.values()].sort((a,b)=>b.sum-a.sum),D=[];
 for(let x of C)if(!D.some(y=>(x.mask&~y.mask)===0n&&x.nz.every(i=>y.v[i]>=x.v[i])))D.push(x);
 A=D;
 for(let x of A){tot=Math.max(tot,x.sum);for(let j of x.nz)if(x.v[j]>best){best=x.v[j];first=n;}}
}
if(N!==2060||best!==95551488||first!==173||tot!==191102976||A.length)throw Error("upper");
const id=new Map(S.map((x,i)=>[x.join(),i]));
const w="00111112021002320111121111111010101033321123321101110101010111111121011233211012111111101011101211330032110121111111010101011101123333300331121110101010101112023200120211111";
let H=new Map([[id.get("541,4,2,1")+",0",1]]);
for(let e of w){
 const J=new Map();for(let [k,x] of H){
  let [i,s]=k.split(",").map(Number);
  for(let j of T[i][+e]){let a=[j,s+S[j][1]].join();J.set(a,(J.get(a)||0)+x);}
 }
 H=J;
}
if(w.length!==173||H.get(id.get("622,4,1,1")+",618")!==best)throw Error("span");
```
