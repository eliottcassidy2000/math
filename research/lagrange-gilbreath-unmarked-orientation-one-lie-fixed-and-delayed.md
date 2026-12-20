# A hidden Pascal orientation costs an extra fixed check under one lie

**FINITE-EXACT lower bounds and named upper banks.** On the [unmarked two-orientation diagnostic](https://github.com/eliottcassidy2000/math/blob/e6381f3c298ade8b6a02d99101199d4f69ebb466/research/lagrange-gilbreath-unmarked-orientation-four-five-pooled.md), distinguish either marked raw word from all 560 bad raw alternatives. Against one silently wrong reply:
- **Seven fixed pools cannot work**, even allowing repetitions. Nine distinct fixed pools suffice. This bounds the optimum by 8–9.
- **Six fixed opening pools and one feedback reread suffice.** No strategy keeping its first five queries fixed can finish in six. The exact delayed-feedback budget with rereads is therefore seven.
- This does not exclude a six-query policy that adapts earlier, or assert that the seven-query repair below is fresh.

### Lower bounds

Restrict any fixed bank to the four named deletion directions in the lower-triangular clock. Every nonzero combination is a deletion rival. At distance three, seven binary checks must form a [7,4,3] perfect Hamming code: its sixteen radius-one balls fill the 128 words. The dual has all seven distinct nonzero three-bit columns in a parity-check matrix, so its nonzero words have weight four. In particular no two of the seven marked pool restrictions can coincide, and none can be zero. Padding a putative shorter bank does not escape this argument.

For a six-query policy with five fixed opening pools, any bad tape of distance at most one from either positive on those first five creates an irresolvable branch: send that positive's truthful first five. The positive has its lie unused, and can always mimic the bad tape's sixth response. So the opening must have distance at least two from both positives. The marked deletion restriction must be the [5,4,2] even-weight code (a parity check with no zero columns), again with distinct nonzero generator columns.

For either count, enumerate increasing sets of restrictions (120 Hamming banks or 168 even-weight banks), with physical reply order immaterial to these necessary distance conditions. On each, for raw difference r XOR b, use the lower-triangular inverse Pascal map to obtain its named vector x and outsider mask u. For each u forbid any pooled outsider sum v with wt(C(x) XOR v) below the target distance, where C is the named generator. For each individual outsider use its one-coordinate restrictions for its domain; when a partial assignment fills u, test the corresponding inequality. This is a necessary and sufficient enumeration for the specified fixed-bank distance problem. There are zero survivors in both banks.

### Upper banks

Use raw masks [512,1450,1448,780,3598,3840] as the common six-query opening. Its two positive signatures coincide and are at distance at least two from every bad tape. Accept the exact signature, reject two or more discrepancies, and reread the disputed pool if there is one discrepancy. Both positives and any remaining bad tape have already spent the lie on that branch; the reread separates them. This gives seven queries but may repeat a physical pool.

For the nine fixed fresh queries, use raw masks [2,1365,270,3084,255,2395,499,1115,3315]. These encode the five noiseless fixed reports in a shortened binary Hamming code: its five data parity-check columns are 3,5,6,9,10 and its four parity columns are 1,2,4,8. The nine raw masks are distinct and no opposing pair has report distance less than three.

### Replay

```js
const wt=x=>{let w=0;for(;x;x&=x-1)w++;return w};
function P(x,t){
 let y=0;for(let i=0;i<12;i++)for(let j=0;j<12;j++)
  if((i&j)===(t?i:j)&&(x>>j&1))y^=1<<i;
 return y;
}
const R=[P(2062,0),P(2062,1)],B=[...new Set(Array.from({length:4096},(_,x)=>x)
 .filter(x=>wt(x)<=3).flatMap(x=>[P(x,0),P(x,1)]))];
const M=[1,2,3,11],U=[0,4,5,6,7,8,9,10];
const field=(z,l)=>l.reduce((v,i,j)=>v|((z>>i&1)<<j),0);
const D=R.flatMap(r=>B.map(b=>r^b));
const lists=new Uint16Array(256);
for(const q of D){const z=P(q,0);lists[field(z,U)]|=1<<field(z,M);}
function find(k,d){
 let checked=0,tries=0;
 function examine(Q){
  const C=Array.from({length:16},(_,x)=>Q.reduce((s,q,i)=>s|((wt(q&x)&1)<<i),0));
  if(C.some((z,x)=>(lists[0]>>x&1)&&wt(z)<d))return false;
  checked++;
  const blocked=Array.from({length:1<<k},(_,v)=>C.reduce((s,q,x)=>s|((wt(v^q)<d?1:0)<<x),0));
  const dom=U.map((_,i)=>Array.from({length:1<<k},(_,j)=>j).filter(v=>!(blocked[v]&lists[1<<i])));
  if(dom.some(a=>!a.length))return false;
  const order=[0,1,2,3,4,5,6,7].sort((a,b)=>dom[a].length-dom[b].length);
  let mask=0;const close=order.map(j=>{
   mask|=1<<j;
   return Array.from({length:256},(_,u)=>u).filter(u=>(u&mask)===u&&(u>>j&1));
  });
  const Y=new Uint8Array(256);
  function extend(i){
   if(i===8)return true;
   const j=order[i];
   next:for(const v of dom[j]){
    tries++;
    for(const u of close[i]){
     const z=Y[u^(1<<j)]^v;
     if(blocked[z]&lists[u])continue next;
     Y[u]=z;
    }
    if(extend(i+1))return true;
   }
   return false;
  }
  return extend(0);
 }
 function banks(start,Q){
  if(Q.length===k)return examine(Q);
  for(let q=start;q<=16-k+Q.length;q++)if(banks(q+1,[...Q,q]))return true;
  return false;
 }
 const possible=banks(1,[]);return {possible,checked,tries};
}
const a=find(5,2),b=find(7,3);
if(a.possible||b.possible||a.checked!==168||b.checked!==120)
 throw Error(JSON.stringify([a,b]));
const six=[512,1450,1448,780,3598,3840],nine=[2,1365,270,3084,255,2395,499,1115,3315];
const dist=(z,Q)=>Q.reduce((s,q)=>s+(wt(z&q)&1),0);
if(R.join()!=='1774,3846'||B.length!==560||dist(R[0]^R[1],six)!==0||
 new Set(nine).size!==9||D.some(z=>dist(z,six)<2||dist(z,nine)<3))throw Error('witness');
```

The unknown orientation is a second possible *positive* world, not an extra error bit. Both orientations here are encodings of the finite Pascal certificate; no part of this test estimates unbounded prime gaps or proves Gilbreath.
