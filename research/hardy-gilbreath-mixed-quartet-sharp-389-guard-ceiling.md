# Sharp guard ceiling 389 for the mixed-quartet grid

Keep the phases through 81 and the cap-11, 76-gap tape of [Euclid's witness](https://github.com/eliottcassidy2000/math/blob/073d256d0aa0e49c6acb2854c70cfd0a67d0e755/research/euclid-gilbreath-mixed-quartets-shortest-all-prime-envelope.md). Use 36 exterior guards preserving its whole 81-site envelope, and four interior switch guards. Allow the 36-guard bank to change. **The minimum possible largest active guard is 389**, improving [Weil's 409 upper bound](https://github.com/eliottcassidy2000/math/blob/2a7f1ead0d861aca9a8dd0e7ae3ed8a379d03e35/research/weil-gilbreath-mixed-quartet-sharp-switch-prime-ceiling.md).

The lower bound needs no switch-prime constraints. Assign each of the 82 exterior sites to one guard, trimming overlaps. The sets of size at least three have total excess e=∑(|set|−2). With 36 guard groups the number of singletons is e−10, and the known maximum excess is 11. At prime ceiling 383 there are 272 disjoint selections of larger sets with excess at least 10. For each, the graph of eligible pairs has at most e−10 odd components if a completion is possible (each odd component needs a singleton). This leaves 17 cases. In each, choose an uncovered vertex with the fewest available pair edges and try each edge of an unused prime color; if permitted, also try reserving the vertex as the singleton. At the end the singleton just needs an unused eligible prime. Every case fails independently of the switch primes. The next prime is 389.

The attaining exterior bank has two quadruples, seven triples, 26 pairs and one singleton. Its four additional switch primes are 113,191,167,173. The replay tests every site in all sixteen blocks. As in [Weil's affine-grid construction](https://github.com/eliottcassidy2000/math/blob/8a94655cd0fb4937a7cc231b36eebc0aae0477cf/research/weil-gilbreath-mixed-quartets-single-parameter-prime-four-cube.md), the switch phase is affine in one bit, and all additional screening primes up to 1,232 can be assigned a constant phase avoiding the envelope. Hence the same CRT and separation argument gives a single admissible 1,232-tuple with these active guards. This is conditional on Dickson for simultaneous prime occurrence, and does not price retuned small phases or primes used only for screening.

## Exact certificates

```js
const bridge=[[10,11,10,5,10,11,10,11,9,9,10,9,11,10,11,10,11,10,9,5,9,9,10,11,10,11,10],[11,10,11],[11,10,8,7,11,10,9,11,10,8,10,11,9,9,10,11,10,11,10,11,7,11,9,10,11,10,9]];
const phase={"2":1,"3":2,"5":2,"7":2,"11":10,"13":7,"17":16,"19":2,"23":19,"29":7,"31":9,"37":3,"41":27,"43":19,"47":1,"53":21,"59":15,"61":35,"67":31,"71":3,"73":5,"79":3};
const digits=x=>Array.from(x,Number);
const records=[];
for(let x of ["335","353","515","533"])for(let y of ["335","353","515","533"]){
 let w=[...bridge[0],...digits("5424"+x+"34"),...bridge[1],...digits("4243"+y+"424"),...bridge[2]];
 if(w.length!==76||Math.max(...w)!==11)throw Error("length/cap");
 let s=0,sites=[0],E=[],word="";
 for(let g of w){sites.push(s+=g);let x=g,a=[g];for(let y of E)a.push(x=Math.abs(x-y));if(a.length===5)word+=a.pop();E=a;}
 if(s!==625||E.join()!=="9,1,0,0")throw Error("endpoint");
 records.push({sites,word});
}
const U=[...new Set(records.flatMap(x=>x.sites))];
if(U.length!==81||new Set(records.map(x=>x.word)).size!==1)throw Error("common observation");
for(let p=2;p<=U.length;p++){
 let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
 if(prime&&(phase[p]===undefined||U.some(s=>(phase[p]+2*s)%p===0)))throw Error("envelope "+p);
}
const uncovered=Array.from({length:626},(_,s)=>s).filter(s=>Object.entries(phase).every(([p,r])=>(r+2*s)%p));
if(uncovered.filter(s=>!U.includes(s)).length!==82||records.some(x=>uncovered.filter(s=>!x.sites.includes(s)).length!==86))throw Error("guards");

const S=uncovered.filter(s=>!U.includes(s)), W=[[83,[63,312,478,561],-1],[97,[93,190,481],-1],[101,[108,310,411,613],-1],[107,[100,207,421],-1],[109,[58,385,603],-1],[127,[15,142,396],-1],[139,[66,205,483],-1],[163,[52,378,541],-1],[179,[45,403,582],-1],[307,[123,430],-1],[211,[375,586],-1],[239,[33,511],-1],[157,[51,522],-1],[197,[256,453],-1],[137,[102,513],-1],[223,[240,463],-1],[151,[222,373],-1],[89,[148,415],-1],[149,[121,568],-1],[313,[297,610],-1],[131,[150,543],-1],[311,[112,423],-1],[257,[268,525],-1],[293,[88,381],-1],[389,[103,492],-1],[233,[217,450],-1],[251,[30,532],-1],[337,[183,520],-1],[331,[261,592],-1],[373,[225,598],-1],[277,[1,555],-1],[181,[235,597],-1],[227,[238,465],-1],[359,[82,441],-1],[103,[480,583],-1],[113,[],0],[191,[],1],[167,[],2],[173,[],3],[193,[177],-1]];
const mov=[[348,346],[345,343],[285,283],[282,280]];
const prime=p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0);
const P=Array.from({length:301},(_,i)=>i+83).filter(prime);
const ok=(p,s)=>U.every(t=>(s-t)%p!==0);
const H=[],edges=[];
for(const p of P){
 const M=new Map(),G=[];
 for(const s of S)if(ok(p,s)){const r=s%p;if(!M.has(r))M.set(r,[]);M.get(r).push(s);}
 for(const L of M.values())for(let m=1;m<(1<<L.length);m++){
  const a=L.filter((_,i)=>m>>i&1);
  if(a.length===2)edges.push([p,...a]);if(a.length>=3)G.push([p,a]);
 }
 if(G.length)H.push(G);
}
let cases=0,oddPass=0;
function test(Z,G,e){
 cases++;
 const V=S.filter(s=>!Z.has(s)),E=edges.filter(([p,u,v])=>!G.has(p)&&!Z.has(u)&&!Z.has(v));
 const by=new Map(V.map(s=>[s,E.filter(x=>x[1]===s||x[2]===s)]));
 const seen=new Set();let odd=0;
 for(const s of V)if(!seen.has(s)){
  const C=[s];seen.add(s);
  for(let i=0;i<C.length;i++)for(const [p,u,v] of by.get(C[i])){
   const t=u===C[i]?v:u;if(!seen.has(t)){C.push(t);seen.add(t);}
  }
  odd+=C.length%2;
 }
 if(odd>e-10)return false;
 oddPass++;
 function pairs(B,used,single){
  if(!B.size)return single<0||P.some(p=>!G.has(p)&&!used.has(p)&&ok(p,single));
  let L=null,j;
  for(const s of B){const z=by.get(s).filter(([p,u,v])=>!used.has(p)&&B.has(u)&&B.has(v));if(!L||z.length<L.length){L=z;j=s;}if(!z.length)break;}
  for(const [p,u,v] of L)if(pairs(new Set([...B].filter(s=>s!==u&&s!==v)),new Set([...used,p]),single))return true;
  return single<0&&e===11&&pairs(new Set([...B].filter(s=>s!==j)),used,j);
 }
 return pairs(new Set(V),new Set(),-1);
}
function solve(i,Z,G,e){
 if(e+H.slice(i).reduce((n,L)=>n+Math.max(...L.map(x=>x[1].length-2)),0)<10)return false;
 if(i===H.length)return test(Z,G,e);
 for(const [p,L] of H[i])if(L.every(s=>!Z.has(s)))if(solve(i+1,new Set([...Z,...L]),new Set([...G,p]),e+L.length-2))return true;
 return solve(i+1,Z,G,e);
}
if(solve(0,new Set(),new Set(),0)||cases!==272||oddPass!==17)throw Error("lower "+[cases,oddPass]);
if(W.length!==40||new Set(W.map(w=>w[0])).size!==40||Math.max(...W.map(w=>w[0]))!==389)throw Error("size");
for(let j=0;j<16;j++){
 const I=records[j].sites;
 for(let s=0;s<=625;s++){
  const init=Object.entries(phase).every(([p,r])=>(r+2*s)%p);
  const good=init&&W.every(([p,L,i])=>(s-(i<0?L[0]:mov[i][j>>i&1]))%p);
  if(good!==I.includes(s))throw Error("guard "+[j,s]);
 }
}

```
