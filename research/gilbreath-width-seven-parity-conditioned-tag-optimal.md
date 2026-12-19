# Parity-conditioned span tags: sharp budgets 3 and 5

After one wrong direction sign and one independent false fresh answer, the [fixed raw-span tag theorem](./gilbreath-width-seven-raw-span-optimal-adaptive-read-frontiers.md) needs five reads with three symbols in the second plane, and six reads with two symbols in both upper planes. Keep the same trustworthy parity information, but let the span tag be a fixed function **of parity and raw span together**. Then the exact budgets at the minimum alphabet are:
```
second plane only: 3 symbols, 3 fresh reads
both upper planes: 2 symbols, 5 fresh reads.
```
All four bounds are sharp on actual consecutive primes. The first construction uses simultaneous selected reads; the second uses the decision-tree verifier on one exceptional parity. No claim is made if the span tag must be independent of parity.

## Upper: color the reports that cannot use three reads

For each parity form the complete wheel report bank with every one-sign deviation, temporarily without a span tag. In each report enumerate its candidate subsets with at least two first-hit labels. To test whether a subset can share a tag with a three-cell simultaneous bank, intersect the difference masks over **all** unlike pairs; whenever the intersection has fewer than three cells, put a hyperedge on that subset's distinct physical spans. If a fixed coloring has no monochromatic hyperedge, every actual tag fiber with mixed labels has three common separating cells. Conversely any such failed fiber furnishes one of the enumerated hyperedges.

For the second plane every parity hypergraph admits three colors. For both planes all but parity 0110101 admit two colors by the same test. On 0110101 use tag zero at 36,48,56 and one at 40,44,52 (unlisted spans zero). The exact no-reread recursion gives 48 mixed-label reports of cost three and two of cost five on that parity. The replay makes the full coloring selection deterministic, not dependent on the unknown signs or word. A transmitter can precompute it from the cap model and then use only P and parity.

## Actual lower bounds

With only second bits the physical spans 48,52,56 have an actual conflict triangle **within parity 1000100**: the six displayed prime starts in the script certify its edges. Two colors therefore fail even with feedback and all cells. The same equal-span pair from [the earlier three-read lower bound](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) forces at least three reads independently of which parity/span tag is used.

With both planes two actual conflict edges, 36–44 and 44–48, occur within the hard parity 0110101. They force spans 36 and 48 to share a tag in *any* binary encoder based on parity and span. Euler's three-label report lies entirely at spans 36 and 48 with that parity, with actual starts 54,115,483; 1,155,929; 21,957,961. Its memoized adaptive game costs five. The replay checks the named three words, common report, no-reread minimax, and genuine primes. A single symbol is already ruled out by either of the two actual edges.

## Replay

```js
function generate(upper){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number), S=w.reduce((a,x)=>a+(x>>1),0), t='', key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.flatMap(x=>upper?[x>>1&1,x>>2&1]:[x>>1&1]));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits,P:2*w.reduce((a,x)=>a+x,0)});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}



const H=new Map(),V=new Map();
for(const [k,ar] of bank){if(new Set(ar.map(e=>e.hot)).size<2)continue;const par=k.slice(0,7),N=ar.length;if(!H.has(par)){H.set(par,new Map());V.set(par,new Set());}
for(const e of ar)V.get(par).add(e.P);
for(let m=1;m<(1<<N);m++){
 const z=ar.filter((_,j)=>m>>j&1);if(new Set(z.map(e=>e.hot)).size<2)continue;
 let s=0;for(let l=0;l<z[0].bits.length;l++){const b=new Map();let all=true;for(const e of z){const q=e.bits[l];if(b.has(q)&&b.get(q)!==e.hot){all=false;break}b.set(q,e.hot);}if(all)s++;}
 if(s>=3)continue;const E=[...new Set(z.map(e=>e.P))].sort((a,b)=>a-b);H.get(par).set(E.join(),E);
}}
return [...H].map(([p,h])=>[p,[...V.get(p)],[...h.values()]]);
}
const color=(V,E,k)=>{const W=[...V].sort((a,b)=>E.filter(x=>x.includes(b)).length-E.filter(x=>x.includes(a)).length),C={};function f(i){if(i===W.length)return true;const w=W[i];for(let c=0;c<k;c++){C[w]=c;if(!E.some(e=>e.every(x=>C[x]===c))&&f(i+1))return true;delete C[w];}return false;}return f(0)?C:null;};
function special(C,upper){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number);if(w.map(x=>x&1).join('')!=='0110101')continue; const S=w.reduce((a,x)=>a+(x>>1),0), t=C[2*w.reduce((a,x)=>a+x,0)]??0, key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.flatMap(x=>upper?[x>>1&1,x>>2&1]:[x>>1&1]));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}


let hist={},hard=[];
for(const [k,ar] of bank){
 if(new Set(ar.map(e=>e.hot)).size<2)continue;
 const l=ar.length,full=(1<<l)-1,M=new Map();
 for(let j=0;j<(upper?56:28);j++){let v=ar.reduce((s,a,i)=>s+(a.bits[j]<<i),0);v=Math.min(v,v^full);if(v)M.set(v,Math.min(3,(M.get(v)||0)+1));}
 const masks=[...M.keys()],c=[...M.values()],memo=new Map();
 function f(A,B){
   const union=A|B;let label=null,diff=false;for(let i=0;i<l;i++)if(union>>i&1){if(label===null)label=ar[i].hot;else if(label!==ar[i].hot){diff=true;break;}}
   if(!diff)return 0;const key=A+","+B+":"+c.join();if(memo.has(key))return memo.get(key);let ans=99;
   for(let i=0;i<c.length;i++)if(c[i]){const v=masks[i],not=v^full;--c[i];ans=Math.min(ans,1+Math.max(f(A&v,(B&v)|(A&not)),f(A&not,(B&not)|(A&v))));++c[i];}
   memo.set(key,ans);return ans;
 }
 const z=f(full,0);hist[z]=(hist[z]||0)+1;if(!hard.length||z>hard[0][0])hard=[[z,k,ar.map(e=>[e.w,e.hot])]];
}return [hist,hard];}
for(const [p,V,E] of generate(false))if(!color(V,E,3))throw [p,V,E];
const failures=[];for(const [p,V,E] of generate(true))if(!color(V,E,2))failures.push(p);
if(failures.join()!=="0110101")throw failures;
const [H,HARD]=special({36:0,40:1,44:1,48:0,52:1,56:0},true);
if(JSON.stringify(H)!=='{"3":48,"5":2}')throw H;
const P=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
function check(p,s){const w=[...s].map(Number);if(!P(p))throw p;for(const g of w){for(let j=1;j<2*g;j++)if(P(p+j))throw [p,j];p+=2*g;if(!P(p))throw p;}let a=w,sig="",hot=-1,bits=[];
while(a.length){const d=7-a.length;if(d>0&&hot<0&&a[0]>1)hot=d;bits.push(...a);const b=a.slice(1).map((x,i)=>x-a[i]);sig+=b.map(x=>1+Math.sign(x)).join("");a=b.map(Math.abs);}
return {sig,hot,bits,span:2*w.reduce((s,x)=>s+x,0),par:w.map(x=>x&1).join("")};}
const X=[[1103581,"3264324",22589513,"7264324"],[5384033,"3642342",61486939,"5642342"],[43079873,"3642346",61486939,"5642342"]];
const Y=[[29577997,"2312343",28853789,"6312343"],[43134029,"4354321",21957961,"6354321"]];
for(const [E,upper,want] of [[X,false,"48,52|48,56|52,56"],[Y,true,"36,44|44,48"]]){
 const out=[];for(const [p,w,q,v] of E){const a=check(p,w),b=check(q,v);const z=a.bits.map((x,i)=>x^b.bits[i]);const d=z.reduce((s,x)=>s+((x>>1)&1)+(upper?((x>>2)&1):0),0);
 if(a.par!==b.par||a.par!==(upper?"0110101":"1000100")||a.hot===b.hot||d>2||[...a.sig].filter((x,i)=>x!==b.sig[i]).length>2)throw [a,b];out.push([a.span,b.span].sort().join());
 }if(out.sort().join("|")!==want)throw out;
}
const T=[[54115483,"2154321"],[1155929,"4354323"],[21957961,"6354321"]];
for(const [p,w] of T)if(!HARD[0][2].some(([v,h])=>v.join("")===w&&h===check(p,w).hot))throw [p,w];
const hardOnly=special({36:0,40:1,44:1,48:0,52:1,56:1},true);
if(hardOnly[1][0][0]!==5)throw hardOnly;
```

The [normalized four-color tag](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) colors one global graph. Here it matters that conditioning on parity is already free: the obstacles move from a graph union to individual report hypergraphs. The [pairwise Frobenius mark](./absolute-shtuka-marked-frobenius-return-trace-one-descent.md) and [named partner in a quotient](./k4-toothpick-chan-pak-and-signed-partner-read.md) are structurally related examples of retaining one trusted mark, but do not imply the bit budgets above. This remains a capped translated-cone result, not Gilbreath at prime 2.
