# Strengthening the wheel destroys the known four-way cores before it changes the fold

In the [fixed span-625 frame](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md), isolate the common raw core `335,353,515,533`. This note asks for a **shared** continuation: all four lanes read the same extra half-gaps, report the same fourth-row observations, and end in one full marked state. It classifies first reset words for that core, not other primitive pieces or maximum packings on the stronger wheel.

| Allowed wheel | Complete set of starts and first reset suffixes |
|---|---|
| 3,5,7,11 | 172:34, 235:424, 277:34, 340:424, 382:34, 445:424 |
| add 13 | 277:34, 340:424 |
| add 17 | 277:34 |
| add 19 | 277:34 |
| add 23 | none |

This is not just a shortest-suffix check. At the eight viable marked starts, the state after the three core gaps has only two four-lane types once the current physical residue is suppressed:
```
(5222,3202,5402,3022)
(5221,3201,5403,3021)
```
Build a labelled graph on ordered tuples of four difference-edge points. Follow a shared letter 1–5 only if all four observations agree. Stop at the first diagonal tuple. With the wheel removed **after arriving at these types**, the reachable stopped graphs have respectively 50 and 16 states, 56 and 15 edges, and diagonal counts 26 and 7. In breadth-first indexing every arc goes to a larger index, and their longest directed paths have lengths four and three. Therefore filtering all shared first resets against any finite extra wheel is a finite exact check. No later shared continuation can avoid a rejected visit in its first-reset prefix.

For realizability of the stronger local state, start 277 with old tape `5424`: its entire four-gap prehistory and the four reset tapes survive through 19. At 340, one prehistory valid through 13 is `3343`. The extra prime 17 kills the latter window at 1207 and 1241. The last reset at start 277 is killed by 23 already at its starting point, 1081=23·47. Candidate starts on a stronger wheel can only disappear, since one must already satisfy the smaller wheel even before supplying later gaps.

## Exact replay

The first part enumerates all length-four starting states on the reference wheel; after identifying the legal four-way cores, chase common letters to the first diagonal. For added primes the listed paths are screened on the actual integers, not just by their old finite residue label. Prehistories for the surviving two entries above can be checked by the same difference update.
```js
const answer=(()=>{
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}

const A=["335","353","515","533"],out=[];
function read(st,w){let [p,...E]=st,s=0,label="";for(let g of [...w].map(Number)){p=(p+2*g)%W;if(!(p%3&&p%5&&p%7&&p%11))return null;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));label+=a.pop();E=a;}return {st:[p,...E],label};}
let seeds=[];
for(let st of S){let s=span(st[0]);if(s<4||s>=625)continue;let z=A.map(a=>read(st,a));if(z.some(x=>!x)||z.some(x=>x.label!==z[0].label))continue;seeds.push([s,st,z.map(x=>x.st)]);}

const primes=[];for(let x=13;x<=500;x++){let ok=true;for(let d=2;d*d<=x;d++)if(x%d===0){ok=false;break;}if(ok)primes.push(x);}
let all=new Map(),trees=[];
function accept(s,st,z){let done=[];function f(w,ar){if(w.length>8)throw Error("unbounded");if(ar.every(x=>x.join()===ar[0].join())){done.push(w);return;}for(let x=1;x<=5;x++){let a=ar.map(y=>read(y,String(x)));if(a.some(q=>!q)||a.some(q=>q.label!==a[0].label))continue;f(w+x,a.map(q=>q.st));}}
f("",z);return done;}
for(let [s,st,z] of seeds){let G=all.get(s)??new Set();for(let w of accept(s,st,z))G.add(w);all.set(s,G);}
function physical(s,w){let set=new Set([s]);for(let a of A){let p=s;for(let b of a+w){p+=+b;set.add(p);}}return [...set].map(t=>527+2*t);}
let surv=[...all].sort((a,b)=>a[0]-b[0]).flatMap(([s,z])=>[...z].map(w=>[s,w,physical(s,w)]));
let initial=surv.map(([s,w])=>[s,w]),result=[];
for(let p of primes){let r=surv.filter(([,w,a])=>a.every(x=>x%p));if(r.length!==surv.length)result.push([p,r.map(([s,w])=>[s,w]),surv.filter(([,w,a])=>a.some(x=>!(x%p))).map(([s,w,a])=>[s,w,a.filter(x=>!(x%p))])]);surv=r;if(!surv.length)break;}
return {initial,result};
})();
console.log(answer);
if(JSON.stringify(answer.initial)!=='[[172,"34"],[235,"424"],[277,"34"],[340,"424"],[382,"34"],[445,"424"]]'||
   answer.result.map(x=>x[0]).join()!=="13,17,23"||
   answer.result.map(x=>x[1].length).join()!=="2,1,0")throw Error("wheel sequence");
```
The result is on wheel-legal local windows only. It does not assert reachability in a strengthened global packing or anything about consecutive primes.
