# Mixed ranked and absolute guards for the eighth Gilbreath bottom

**FINITE-EXACT.** In the [13-test hybrid model for all eight bottoms](https://github.com/eliottcassidy2000/math/blob/970d2ca1597f4d33362d4d695f14f1d1eeb8f5d5/research/heraclitus-gilbreath-eight-gap-13-ranked-plus-absolute-guards.md), ask only for the eighth bottom to be binary on the same 45 startup prefixes. A guard is either one ranked prime-divisibility check or one absolute composite exclusion. A whole-packet prime test does not cost one in this model. The terminal-only optimum is **11** under both the capped and pinned conventions. There are 19 optimum banks for the cap and 26 for the pin; the pinned condition admits seven new banks, not a lower cost.

**Upper bound.** Test 3 at ranks 1–7 and forbid 25, 49, 77 and **any one of** 115, 119, 121, 125. Each of these four 11-test banks hits every bad terminal tape, even with the capped endpoint. This translates [the terminal whole-wheel hybrid](https://github.com/eliottcassidy2000/math/blob/7607023b25b21456a2e64856bb44e6b882e9ac16/research/erdos-gilbreath-eight-span-terminal-absolute-and-hybrid-frontier.md) to ranked costs: the eighth *ranked* 3-test is unnecessary. This improves on the terminal-only pure ranked budget of 12.

**Lower bound.** There are 28 pinned bad-tape guard masks with positive integer weights summing to 211, such that a single guard hits masks of combined weight at most 25. Thus eight guards can cover weight at most 200. The integer certificate below needs no optimization to verify. It is the fractional version of the disjoint-witness argument, useful when insisting on disjoint rejection sets leaves a weaker certificate. The fractional certificate alone does not rule out nine or ten guards. The exhaustive integer branch below rules out both. It branches on all tests in the first unhit minimal clause, and prunes only by a disjoint packing of unhit clauses or by the current best cost.

The capped optimum banks need not all test rank 7 at 3: one alternative uses 3 at ranks 1–6, 11 at rank 3, 7 at rank 4 and excludes 25, 49, 65. The literal replay counts 3,099 terminal failures in the capped model and 1,629 in the pinned model. These are failures of hypothetical tapes, not actual consecutive-prime counterexamples.

## Replay

The enumerator is adapted from the linked all-eight hybrid replay. The separate last-height test is the only cooling change. Number the predicate bits by the sorted odd primes through 100 at each rank, then by absolute odd value, beginning at 1.

```js
const z=new Uint8Array(2000),P=[];
for(let i=2;i*i<z.length;i++)if(!z[i])for(let j=i*i;j<z.length;j+=i)z[j]=1;
for(let i=3;i<z.length;i+=2)if(!z[i])P.push(i);
const masks=[new Set(),new Set()],count=[0,0],bad=[0,0];let E=[];const U=P.filter(p=>p<=100);
for(let n=0;n<=44;n++){
 if(n){let x=(P[n]-P[n-1])/2,v=[x];for(const y of E){x=Math.abs(x-y);v.push(x);}E=v;}
 const p=P[n],S=(P[n+8]-p)/2;
 const path=[];const lanes=Array.from({length:9},(_,i)=>new Uint8Array(E.length+i));lanes[0].set(E);
 function visit(k,at,last){
  if(k===8){count[0]++;if(at===S)count[1]++;if(last>1){
   let key=0n;for(let j=0;j<8;j++){let x=path[j];if(!z[x])continue;key|=1n<<BigInt(8*U.length+(x-1)/2);for(let l=0;l<U.length;l++)if(x%U[l]===0)key|=1n<<BigInt(j*U.length+l);}bad[0]++;masks[0].add(key);if(at===S){bad[1]++;masks[1].add(key);}
  }return;}
  for(let x=at+1;x<=S-(7-k);x++){
   path[k]=p+2*x;let v=x-at;lanes[k+1][0]=v;
   for(let i=0;i<lanes[k].length;i++){v=Math.abs(v-lanes[k][i]);lanes[k+1][i+1]=v;}
   visit(k+1,x,v);
  }
 }
 visit(0,0,0);
}

const bit=i=>1n<<BigInt(i), off=8*U.length;
const base=Array.from({length:7},(_,j)=>bit(j*U.length)).reduce((a,b)=>a|b,0n);
for(const v of [115,119,121,125]){
 const bank=[25,49,77,v].reduce((a,p)=>a|bit(off+(p-1)/2),base);
 if([...masks[0]].some(m=>!(m&bank)))throw Error("upper bank");
}
const weighted=[["1752396533364791586653355980656291944522363806455612056956458332323840",6],["25711008708143844408671393477458760096680276429199872452722688",22],["29332421973859896096597713172902694922958399943995232527279454897045504",6],["662594609238561274233531241233963776496749685778920581812834087571816448",13],["4196261778848662782760331564264431475090274255079637526837160563483607060",4],["220990682830633794396885523114314816602416135662888623356863707866988544",3],["1752396533364791586653355980656275993787365125415308383322857193603090",3],["3702385253972713594848680660754038636211235977905763476653998080",12],["25711008708143844408671393477458601640364692633490424655249408",3],["27714825173830857708917692267681517082540171278586129816929074535202816",14],["1545991181681086288385385313150053701349048409766166588374982783200657428",2],["4113761393303015105387422956393377609335602406579377598478942208",13],["1234128417990904531616226886918013354106069486109556285582082048",2],["57849769593323649941811380522812872973147597370516871296581632",4],["503876513321758756647883114451869990468418667728950141391239418215556592959618",22],["28490408919551447314530672199479561077022773807613766810037549418141450240",3],["947810625017014680281262249153033891662337483747586503124145143808",1],["947810625017014680281262249166326170827905036223446003370183098368",19],["1727121583364337861845855654012195090030830302519176596621822558994497",10],["29152976568843341438124408762258155520458080268942123919333151744397934592",3],["6903431343457260702421922550719965508596207078612668244749653479784513",8],["947810625017014680281485256605019197418383865844725835278034403328",5],["829180030837638982179652439648039902901456744793609952875773957",3],["1234128417990904531616226886918012878737051899226873747522715648",7],["22232307289989001154519815783748173936626638103446209587406435418430490481262592",11],["109524783335299474165837625587147860067185987887655429286698044882944",7],["462798156746589199356085082594254829526436963507790163373719553",4],["121319760002177879076004444687718948482148548821661069491568237346816",1]];
const weights=new Map();let total=0;
for(const [label,w] of weighted){
 let m=BigInt(label);if(!masks[1].has(m)||w<=0)throw Error("bad pinned certificate");
 total+=w;
 for(let x=m;x;x&=x-1n){const b=x&-x;weights.set(b,(weights.get(b)??0)+w);}
}
if(total!==211||Math.max(...weights.values())!==25||bad.join()!=="3099,1629")throw Error("certificate");
const pc=x=>{let a=0;for(;x;x&=x-1n)a++;return a;};
const cut=8*U.length;
function solve(M){
 const A=[];
 for(const z of [...M].sort((x,y)=>pc(x)-pc(y)))if(!A.some(x=>(x&z)===x))A.push(z);
 const seen=new Set();let best=16,W=[];
 function dfs(s){
  const n=pc(s);if(n>best||seen.has(s))return;seen.add(s);
  const z=A.find(x=>!(x&s));
  if(z===undefined){if(n<best){best=n;W=[];}W.push(s);return;}
  let u=0n,L=0;
  for(const x of A)if(!(x&s)&&!(x&u)){u|=x;L++;}
  if(n+L>best)return;
  for(let x=z;x;x&=x-1n)dfs(s|(x&-x));
 }
 dfs(0n);
 return {clauses:A.length,best,banks:W.map(s=>Array.from({length:Math.max(300,8*U.length+126)},(_,i)=>i).filter(i=>s&bit(i)).map(i=>i<cut?'r'+(Math.floor(i/U.length)+1)+':'+U[i%U.length]:'v'+(2*(i-cut)+1)))};
}

const results=masks.map(solve);
if(results.map(({clauses,best,banks})=>[clauses,best,banks.length].join(":")).join()!=="553:11:19,426:11:26")throw Error("integer optimum");
console.log(results);
```
