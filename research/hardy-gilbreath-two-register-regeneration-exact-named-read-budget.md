# The first Gilbreath handoff: exact cost of regenerating the two marks

The [21-receipt audit](https://github.com/eliottcassidy2000/math/blob/5a1dd82248641590d03cfe46eac4f2a4b3884c95/research/hardy-gilbreath-two-register-handoff-21-prime-receipts.md) retains the incoming maximum and its last address to check a long receipt. This note asks how many **named incoming integer heights** are needed to regenerate the pair at the first touching anchor, 353,917. It is a weaker observer than [Lagrange’s full old skyline](https://github.com/eliottcassidy2000/math/blob/566ff58dd3e6d1b019bb2748f0c2ed75edc82a3c/research/gilbreath-first-touching-receipt-exit-height-budget.md): we give away only the complete parity tape, old pair (8,6), and the old binary tail starting at depth 14. The next actual half-gap is 2.

**Result.** The next cap 6 needs exactly six reads, uniquely at depths 0–5. The next pair (6,7) needs exactly nine, uniquely at **0–5,11,12,13**. In contrast, the full-skyline observer’s nine-read bank for the full outgoing skyline is 0–5,8,9,12; that bank does not regenerate the outgoing pair under the weaker input. The alternatives in this experiment are *integer lifts* of the real edge, not claims of separate prime histories.

## A direct proof

The incoming edge at depths 0–13 is `3,4,0,1,0,0,8,5,4,4,4,3,2,2`. In the allowed lifts, before depth 6, heights can be any value of the right parity at most 8; depth 6 is pinned to 8; depths 7–13 are at most 7, with known parity. The binary tail is entirely known. These independent ranges describe exactly 163,840,000 lifts.

Write `b[0]=2` and `b[j+1]=abs(b[j]-a[j])`. On the actual edge, the output through depth 14 is `2,1,3,3,2,2,2,6,1,3,1,3,0,2,0`. Single alternatives to the old readings at sites 0–5, respectively `5,0,2,3,2,2`, each already give cap 8 at last depth 7. Therefore all six sites must be read. With these fixed, the known old 8 takes the carry to 6 at depth 7. Site 7 is odd between 1 and 7, so the carry at depth 8 is odd and at most 5. Sites 8–10 are even and at most 6, so the odd carry stays at most 5. Site 11 can take that to at most 6; sites 12–13 and the binary tail then never increase it past 6. This proves the exact cap result.

The address needs more. Changing site 12 alone to 6 puts a second 6 at depth 13, so site 12 is mandatory. Fix the seven mandatory sites. Each j in 7–10 can be independently changed to 1 if j=7, or to 0 otherwise. Pair this change with 11→7 and the next mark becomes (6,12); pair it with 13→6 and the next mark becomes (6,14). Also, combining 11→1 with 13→6 gives (6,14). These discrepancies force a vertex cover of the graph K₂,₄ with its two-vertex shore joined by an edge: the only two-site cover is {11,13}. Reading those two sites suffices: the fixed 3 at site 11 takes the odd carry down to at most 2, and the fixed 2s at sites 12 and 13 keep it there. The tail cannot produce another 6. This is also a lower bound along the actual transcript of an adaptive named-height reader: an unqueried change support follows the same transcript.

The location obstruction is graph-structured even though the cap obstruction is a set of mandatory vertices. Unlike a finite guard count or a phase alias, this edge cover is about exact unsigned carry propagation. The [actual-prime two-register collision](https://github.com/eliottcassidy2000/math/blob/0bc58ff7fa31d05852815c3bbade2087f474af24/research/gilbreath-two-register-exit-not-autonomous-actual-primes.md) is a different result: it establishes nonautonomy on two actual local prime windows without counting named reads at this anchor.

## Exact replay

The binary-tail assertion is part of the actual-prime handoff replay above. The following independent sieve extracts the finite right-edge fringe preceding the anchor directly from consecutive primes; the local range scan then checks the certificates. The state additionally contains the actual parity of the binary suffix, whose first 66 entries suffice for all tested lifts to become binary.

```js
const end=353921, S=new Uint8Array(end+1), p=[];
for(let x=2;x<=end;x++)if(!S[x]){if(x>2)p.push(x);for(let y=x*x;y<=end;y+=x)S[y]=1;}
const z=p.length-2,g=(p[z+1]-p[z])/2,h=14; 
let a=Array.from({length:80},(_,i)=>(p[z-79+i]-p[z-80+i])/2), A=[];
while(a.length){A.push(a.at(-1));a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));}
if(g!==2||A.slice(0,h).join()!=="3,4,0,1,0,0,8,5,4,4,4,3,2,2")throw Error(A);
const M=8,L=6;
const D=A.slice(0,h).map((v,i)=>i===L?[M]:Array.from({length:(i<L?M:M-1)+1},(_,j)=>j).filter(j=>j%2===v%2));
const unknown=D.map((d,i)=>d.length>1?i:-1).filter(j=>j>=0);
function f(vals){
  let v=g,m=1,l=-1;
  for(let i=0;i<A.length;i++){
    if(v>=m&&v>1){m=v;l=i;}
    if(i>=h&&v<=1)return [m,l];
    v=Math.abs(v-(i<h?vals[i]:A[i]));
  }throw Error("tail");
}
const target=f(A);
function bank(which){
 const must=[];
 for(const i of unknown) if(D[i].some(y=>{const W=A.slice();W[i]=y;return f(W).slice(0,which).join()!==target.slice(0,which).join()}))must.push(i);
 const opt=unknown.filter(i=>!must.includes(i)), count=[];
 function works(pins){
  const P=new Set(pins), W=A.slice(); let examined=0;
  function go(i){
    if(i===h){examined++;return f(W).slice(0,which).join()===target.slice(0,which).join();}
    for(const x of P.has(i)?[A[i]]:D[i]){W[i]=x;if(!go(i+1))return false;}
    return true;
  }
  return [go(0),examined];
 }
 let best=Infinity,good=[];
 for(let mask=0;mask<1<<opt.length;mask++){
   const pins=[...must,...opt.filter((a,i)=>!!(mask&(1<<i)))].sort((x,y)=>x-y);
   if(pins.length>best)continue;
   const [pass,examined]=works(pins);
   if(pass){if(pins.length<best)good=[];best=pins.length;good.push({pins,examined});}
 }
 return {must,best,good};
}
const result={g,A:A.slice(0,25),D,target,lifts:D.reduce((v,d)=>v*d.length,1),cap:bank(1),pair:bank(2)};
if(result.cap.best!==6||result.pair.best!==9||result.pair.good.length!==1||result.pair.good[0].pins.join()!=='0,1,2,3,4,5,11,12,13')throw Error(JSON.stringify(result));
console.log(result);
```
