# Cap 13: the exact one-hot depth rises to 43

Use normalized digits g=(physical gap)/2−1, with at most one digit at least 4, and all digits at most 13 (physical gap cap 28). Apply adjacent absolute differences. A prime vetoes a cone if its endpoint offsets, obtained by partial sums of g+1, exhaust the residues of that prime. Hexadecimal d means 13.

The first binary depth forced by admissibility is **43**. The unique inclusion-minimal prime bank at this depth is **3, 5, 7, 11, 13, 19**. At caps 11 and 12, 13 could be traded for other primes at the sharp depth; at cap 13 it cannot, even with all other primes allowed. This is a finite wheel statement and applies as an upper bound to actual prime strips above 43 under the stated gap constraints.

[Earlier cap-11 and cap-12 classification](https://github.com/eliottcassidy2000/math/blob/76a4ef1447622522ed2f49f3c744c1cb3415c5f9/research/fermat_gilbreath_one_hot_depth42_prime_exchange_20261214.md).

## Certificates

At depth 42 the complete admissible nonbinary bank has six cones (three reflected pairs), all apex 2, all using digit d:
- `1013210123213123131321223221013210d02120210`
- `0101322123213123131321223221013210d02132101`
- `0101322123213123131321223221013210d31202101`
- `01202120d0123101223221231313213123210123101`
- `10123120d0123101223221231313213123212231010`
- `10120213d0123101223221231313213123212231010`

At depth 43 the following words have just the listed veto and apex at least 2. They prove each prime necessary:
- 3: `21212002230123010323200401012323212102002303`
- 5: `22022213101232131010102122222021220222a31010`
- 7: `01232221321223222123122232101321010180213212`
- 11: `01232122202131232213212220222120210d01012021`
- 13: `0101322123213123131321223221013210d021321012`
- 19: `0123210122021312310213212223210123210b212022`

Starting with tests 3,5,7,11,19, there are 266 bad words left, with these complete veto sets:
- {13}: 6
- {13,17}: 62
- {13,17,23}: 172
- {13,17,31}: 4
- {13,17,23,31}: 6
- {13,17,23,29}: 4
- {13,17,29}: 2
- {13,23}: 10

All contain prime 13, proving sufficiency. Width 44 means 45 offsets, so no prime greater than 43 can be a veto. The canonical recursion chooses the nonbinary left-prefix parent if available, otherwise the nonbinary right-suffix parent. One of the parents is necessarily nonbinary. At widths below five, all words are generated directly. The recursion keeps residue masks of all tested primes; a subword of a passing word also passes. At the terminal widths, the replay recomputes apex and residue masks literally. A surviving depth-42 word contains a nonbinary cell at every lower depth. Neither actual realization of the six cones nor the prime-3 edge is proved.

```js
"use strict";
function actual(w){
 let x=[...w].map(x=>parseInt(x,16)), s=[0];for(const d of x)s.push(1+d+s.at(-1));
 while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return [x[0], [3,5,7,11,13,17,19,23,29,31,37,41,43].filter(p=>new Set(s.map(a=>a%p)).size===p)];
}
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w===W){onHit(txt);return;}
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}

const witnesses={"3":"21212002230123010323200401012323212102002303","5":"22022213101232131010102122222021220222a31010","7":"01232221321223222123122232101321010180213212","11":"01232122202131232213212220222120210d01012021","13":"0101322123213123131321223221013210d021321012","19":"0123210122021312310213212223210123210b212022"};
const prev=["1013210123213123131321223221013210d02120210","0101322123213123131321223221013210d02132101","0101322123213123131321223221013210d31202101","01202120d0123101223221231313213123210123101","10123120d0123101223221231313213123212231010","10120213d0123101223221231313213123212231010"];
const full={"13":6,"13,17":62,"13,17,23":172,"13,17,31":4,"13,17,23,31":6,"13,17,23,29":4,"13,17,29":2,"13,23":10};
function check(w,D,V){
 if(w.length!==D+1||[...w].some(c=>parseInt(c,16)>13)||[...w].filter(c=>parseInt(c,16)>=4).length>1)throw Error(w);
 const [ap,v]=actual(w);
 if(ap<2||String(v)!==String(V))throw Error(JSON.stringify([w,ap,v,V]));
}
for(const [q,w] of Object.entries(witnesses))check(w,43,[+q]);
for(const w of prev)check(w,42,[]);
const B=[3,5,7,11,19], E={}, old=[];
scan(13,1,43,B,w=>{const [ap,v]=actual(w);if(ap<2||!v.includes(13))throw Error(w);E[v]=(E[v]||0)+1;});
if(Object.keys(full).some(k=>full[k]!==E[k])||Object.keys(E).length!==Object.keys(full).length)throw Error(JSON.stringify(E));
scan(13,1,42,[...B,13,17,23,29],w=>{if(!actual(w)[1].length)old.push(w)});
if(String(prev.sort())!==String(old.sort()))throw Error(JSON.stringify(old));
console.log({E,old});
```
