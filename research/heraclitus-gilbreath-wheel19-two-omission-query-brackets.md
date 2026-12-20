# Exactly two omitted primes: sharp translated 19-wheel query counts

## Completion: exact budgets are 10 and 15

The **16 remaining pairs all occur** in the very same two phases. Together with the original certificate below, the two realizability graphs are complete, giving exact query budgets **10** and **15**. In the baseline-six phase the final pair, offsets 4 and 48, occurs at start **44,478,836,489,023**. Largest new endpoint: **134,397,754,310,933**. The finite results establish exact budgets only in the stated translated charts.

```js
const R=[[6,4,48,44478836489023],[9,2,8,44954963183159],[9,2,32,40488934916459],[9,8,30,40294291237229],[9,8,44,134397754310849],[9,8,68,57603970023629],[9,12,14,78840529507769],[9,12,50,43775897965829],[9,14,72,42403711920599],[9,24,44,54687874621409],[9,32,44,78426372144149],[9,32,68,59309156126249],[9,32,72,102129582194669],[9,44,54,115213833524819],[9,54,72,47769900518369],[9,72,78,41906699804999]];
const Q={6:{s:5922853,o:[0,16,34,46,60]},9:{s:3933959,o:[0,18,42,60,84]}};
const M=9699690,nMax=Math.max(...R.map(([a,, ,w])=>w+Q[a].o.at(-1)));
const L=Math.floor(Math.sqrt(nMax)),u=new Uint8Array(L+1),p=[2];
for(let i=3;i<=L;i+=2)if(!u[i]){p.push(i);for(let h=i*i;h<=L;h+=2*i)u[h]=1;}
function prime(n){for(let i of p){if(i*i>n)return true;if(n%i===0)return false;}return true;}
for(let [a,h,k,w] of R){
 const {s,o}=Q[a];
 if(w%2!==1||w%M!==s)throw Error("phase");
 const got=[];for(let i=0;i<=o.at(-1);i+=2)if(prime(w+i))got.push(i);
 const exp=[...o,h,k].sort((a,b)=>a-b);
 if(String(got)!==String(exp))throw Error("interval");
}
if(nMax!==134397754310933||R.length!==16)throw Error("coverage");
```

## Initial bracket (historical)


For the [same two sharp single-omission phases](https://github.com/eliottcassidy2000/math/blob/86b66ef01a96ffd6755eb86aa617dc8592711e78/research/heraclitus-gilbreath-translated-wheel19-all-offsets-and-sharp-read.md), ask a different decision question: **zero omitted primes or exactly two**. The visible chart and phase are fixed; the only observations allowed are named interior primality queries, and the absolute starting prime is not visible. The exact worst-case budget lies in **[9,10]** for baseline 6, and **[14,15]** for baseline 9. This is not a claim that any pair is impossible.

Encode possible double omissions by edges on the m candidate positions. A deterministic zero-error tester on a true consecutive window gets only negative answers, so its query set must meet every realizable edge. Conversely, query a vertex cover and return two omissions as soon as any answer is positive. Thus the exact budget for the phase is the minimum vertex-cover number. Trivial upper bound: test m−1 positions. For the lower bound it suffices to prove there is no three-vertex independent set in any verified subgraph of the realizability graph.

Exact witness starts below realize **54 of 55** pairs for baseline 6 and **105 of 120** for baseline 9 with the original 19# phase and no third omission. In both cases the missing-edge graph is triangle-free. For baseline 6 the only pair lacking a witness here is {4,48}. For baseline 9 the 15 missing edges of this certificate need not be absent from the full graph: if there is any truly unrealizable edge, the lower endpoint is sharp; if every edge is realizable, the upper endpoint is sharp. The complete lists and primality replay below establish only positive witnesses, not a search-exhaustion claim.

Conditional comparison: the linear forms conjecture would realize every pair at both phases. For a chosen edge the five marked sites and two extra sites meet no obstruction at wheel primes by construction. For each other candidate site, prescribe divisibility by a different prime greater than the entire window (greater than 84) using CRT. At those primes all seven wanted offsets differ from the eliminated site's offset mod the guard prime; at other primes above 19 seven forms cannot cover a prime. Thus the seven wanted forms remain admissible and no other interior prime survives at sufficiently large starts. Unconditionally, forcing every positive witness still requires a check or a new prime-pattern theorem.

## Exact replay (JavaScript)

```js
const Q=[{"a":6,"x":3,"s":5922853,"o":[0,16,34,46,60],"H":[4,6,10,18,24,28,30,40,48,54,58],"R":52956530563,"pairs":{"10,58":38329398043,"6,28":100291017763,"6,48":131533719253,"40,58":269686403923,"54,58":340814230693,"10,24":422340125143,"10,54":544614417283,"28,58":568572651583,"6,10":671108074573,"18,40":728976425113,"18,54":966279340963,"6,18":1001673509773,"24,48":1060812519703,"4,54":1145733305653,"6,54":1211788194553,"28,48":1213136451463,"30,58":1253273768683,"18,30":1408817997523,"6,30":1743631896943,"28,30":1782440356633,"28,40":2008656526813,"24,54":2304390375223,"10,30":2695656470443,"40,54":2814865660543,"6,40":2900116235953,"4,18":3014950865863,"10,48":3074584559983,"4,28":3082014522523,"10,28":3203241248143,"18,58":3211650879373,"18,28":3572265954193,"24,40":3647419152313,"4,40":3672250358713,"6,58":3677594887903,"4,6":4391356276243,"48,54":4866951476323,"18,48":5001922662673,"24,30":5030362153753,"28,54":5322060931123,"10,40":5582012623123,"4,10":5767742287243,"18,24":5809557650833,"30,48":5882887307233,"6,24":5967565600933,"40,48":6250835347693,"48,58":6602497608643,"30,40":6925865873863,"4,58":7473132083353,"24,28":8689308314623,"30,54":9164146938883,"4,24":9766837177033,"4,30":9962198633323,"10,18":12104093878813,"24,58":12697841002783}},{"a":9,"x":10,"s":3933959,"o":[0,18,42,60,84],"H":[2,8,12,14,24,30,32,38,44,50,54,68,72,74,78,80],"R":1309141994189,"pairs":{"12,38":63090717719,"12,80":150455825549,"38,54":240662942549,"2,54":294777513059,"2,78":298589491229,"8,32":337485248129,"50,72":406692536279,"24,38":409709139869,"38,74":470564994929,"2,38":529141422839,"2,74":568328170439,"2,30":590618058059,"50,78":613228035449,"68,74":691077747389,"8,14":938885427509,"50,68":1213881338699,"12,24":1290848378849,"12,30":1437459193199,"44,78":1520013254789,"2,72":1837901195159,"68,78":1846359324839,"50,74":2010410181809,"44,72":2375642309069,"32,80":2434335133259,"50,54":2711067288959,"24,72":3202725175679,"8,12":3238022347589,"2,14":3535298446709,"12,32":3543349189409,"12,74":3876863330369,"12,68":4242085757939,"12,44":4384360810859,"8,54":4444304895059,"8,38":4782271193729,"30,74":4833640751969,"14,68":4973830371539,"38,72":5065841630879,"72,74":5204760591059,"14,78":5295743683259,"30,44":5655767076989,"44,80":5879092739549,"24,30":5885155045799,"24,78":6001561025489,"50,80":6411314729849,"2,80":6430908103649,"24,32":6478795473179,"14,38":6480813008699,"24,80":6483237931199,"12,72":6710899355189,"14,74":6986554845299,"8,74":7016992472519,"44,68":7660625102159,"68,72":7739037396119,"2,24":7768456555889,"30,38":7800145443119,"8,50":8138315435279,"32,78":8620128136649,"44,74":8721819686609,"8,24":9575731895759,"30,68":10627217090519,"32,54":10655540185319,"38,44":10690672462499,"54,78":10884423770249,"24,54":10911466505969,"24,50":11173872219539,"2,44":11728839982889,"32,50":12557678493389,"30,32":12585817294079,"78,80":12927566471849,"32,38":12988810314509,"14,54":13112219470379,"44,50":13590773075909,"54,74":13917478034489,"72,80":13977509415899,"2,50":14069190885779,"14,80":14147273390279,"38,50":14240138222339,"74,80":15656719748699,"24,74":17085086398409,"30,78":17202772737179,"12,78":17530011178709,"30,80":17989805583779,"8,72":20154175010999,"14,44":20750424654989,"24,68":20932274443109,"2,68":21321687897539,"14,24":21466155080399,"38,80":22808960764619,"14,30":23595954812459,"68,80":23814304534049,"14,32":25324478369219,"32,74":25874344095629,"12,54":26364314236289,"54,68":27015153735599,"38,68":27337018548869,"8,78":27572866511219,"14,50":28420532120009,"54,80":28749312812249,"8,80":30108229681559,"74,78":30331293452489,"2,12":31757458272569,"30,54":32075346212939,"30,50":33401904916409,"30,72":34072231092929,"38,78":38045486008559}}];
const M=9699690;
const nMax=Math.max(...Q.flatMap(q=>[q.R,...Object.values(q.pairs)].map(w=>w+q.o.at(-1))));
const L=Math.floor(Math.sqrt(nMax)),u=new Uint8Array(L+1),p=[2];
for(let i=3;i<=L;i+=2)if(!u[i]){p.push(i);for(let h=i*i;h<=L;h+=2*i)u[h]=1;}
function prime(n){for(let i of p){if(i*i>n)return true;if(n%i===0)return false;}return true;}
for(let q of Q){
 const H=[];
 for(let i=2;i<q.o.at(-1);i+=2)if(!q.o.includes(i)&&[3,5,7,11,13,17,19].every(p=>(q.s+i)%p))H.push(i);
 if(String(H)!==String(q.H))throw Error("capacity");
 for(let [h,w] of [["",q.R],...Object.entries(q.pairs)]){
  const edge=h?h.split(",").map(Number):[];
  if(w%2!==1||w%M!==q.s||edge.some(v=>!q.H.includes(v))||new Set(edge).size!==edge.length)throw Error("phase or edge");
  const got=[];for(let i=0;i<=q.o.at(-1);i+=2)if(prime(w+i))got.push(i);
  const exp=[...q.o,...edge].sort((a,b)=>a-b);
  if(String(got)!==String(exp))throw Error("interval");
 }
 for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let k=j+1;k<H.length;k++)
  if(!q.pairs[[H[i],H[j]]]&&!q.pairs[[H[i],H[k]]]&&!q.pairs[[H[j],H[k]]])throw Error("independent triple");
 if(Object.keys(q.pairs).length!==(q.a===6?54:105))throw Error("pair count");
}
if(nMax!==38045486008643)throw Error("coverage");
```
