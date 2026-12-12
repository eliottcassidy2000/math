# The least full wheel that lifts the gap-20 exchange is 127#

The [two-site physical retreat](gauss_gilbreath_gap20_peak_geodesics_and_quotient_shortcuts_20261212.md) does not generally lift to exact CRT wheel images. [Hardy](https://github.com/eliottcassidy2000/math/commit/0ba9a276505f42e90d121bd92f86943a7abccbf0) proved this for the original 89# wheel even at a three-site retreat, and certified two large auxiliary primes for the original direct routes. Here is the sharp small-prime answer for a two-site retreat, **keeping all six base words**.

For any fixed prime bank, the vertex set consists of exact survivor sets of an odd start address modulo its squarefree product, in the common 208-site envelope. A step is a physical deletion, insertion or one-for-one swap, not a single address-coordinate change. Require at least 198 sites throughout.

* The least full primorial that connects the two peak families is **127#**. Through 113# the 46,771 states still leave the 5 and 26 peak groups separate. At 127# there are 57,291 states, and all peaks connect.
* Starting with 89#, under the optimal maximum-prime cap 127, the minimum number of extra primes is **two**. The only successful pairs are **{103,127}** and **{109,127}**. Any supplement without 127 is a subgraph of 113#: every extra prime above 89 can choose a class disjoint from the envelope. Adding 127 alone leaves two components; check the six possible companions.
* The two repairs have genuinely different lift costs. With {103,127}, five physical actions suffice and every set enters binary by depth **13**. This is sharp in both coordinates. With {109,127}, **seven** physical actions are necessary even without a horizon cap, and a shortest route has depth **14**. Depth 13 cannot connect any two peaks in different groups with that pair.

For example, for {103,127} start from the left peak with additional omission 148. Delete 280 and 1134, swap out 36 for 78, and then insert 444 and 1176. For {109,127}, from the left peak with additional omission 844, delete 36 and 1134; swap out 280 for 78, 958 for 444, and 504 for 844; then insert 1176 and 958. All offsets are ordinary. In the second route 958 is a temporary omission common to neither endpoint. This illustrates why counting direct bridges alone misses one minimum prime pair.

## Certificate

Process each prime by unioning a whole residue class in the envelope with the current omitted mask. Discard states with more than ten omissions or touching a base site. Each remaining mask corresponds to a whole wheel image by CRT; no smaller choice of survivors is assumed. For edges, one-bit changes are direct lookups; equal-size swaps group by their common omitted mask after removing one bit. Union-find gives the exact peak groups; multi-source BFS from the five peaks gives sharp action distances. Re-run BFS on masks with binary entry depth at most 13 and then 14 to certify the extra depth in the second pair. Depth 30 is unrestricted here: the [full residue-admissible 198–200 bank](https://github.com/eliottcassidy2000/math/commit/a760487a0d599973215e1a1070699a618a2b4c13) has depth at most 29. No actual prime occurrence is asserted.

```js

const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};


const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};


const L=[[78,444,576,828,1054,1176,1234,148],[78,444,576,828,1054,1176,1234,504],[78,444,576,828,1054,1176,1234,804],[78,444,576,828,1054,1176,1234,1078],[78,444,576,828,1054,1176,1234,844]].map(s=>mask(s.map(x=>x/2))),R=[[36,280,576,828,1134,1234,148,16],[36,280,576,828,1134,1234,148,594],[36,280,576,828,1134,1234,148,706],[36,280,576,828,1134,1234,148,1054],[36,280,576,828,1134,1234,148,1114],[36,280,576,828,1134,1234,148,1458],[36,280,576,828,1134,1234,504,16],[36,280,576,828,1134,1234,504,594],[36,280,576,828,1134,1234,504,706],[36,280,576,828,1134,1234,504,1054],[36,280,576,828,1134,1234,504,1114],[36,280,576,828,1134,1234,504,1458],[36,280,576,828,1134,1234,804,16],[36,280,576,828,1134,1234,804,594],[36,280,576,828,1134,1234,804,706],[36,280,576,828,1134,1234,804,1054],[36,280,576,828,1134,1234,804,1114],[36,280,576,828,1134,1234,804,1458],[36,280,576,828,1134,1234,1078,16],[36,280,576,828,1134,1234,1078,594],[36,280,576,828,1134,1234,1078,706],[36,280,576,828,1134,1234,1078,1054],[36,280,576,828,1134,1234,1078,1114],[36,280,576,828,1134,1234,1078,1458],[36,280,576,828,1134,1234,540,706],[36,280,576,828,1134,1234,960,1458]].map(s=>mask(s.map(x=>x/2)));
const decode=a=>U.flatMap((x,i)=>a&bit[i]?[2*x]:[]);
const cons=[...new Set(X.flat())], N=mask(cons);
const primeClasses=P.filter(p=>p>2).map(p=>Array.from({length:p},(_,i)=>mask(U.filter(x=>x%p===i)))).filter(h=>h.every(Boolean)).map(h=>h.filter(s=>s!==0n && !(s&N)&&count(s)<=10));
const ok=a=>primeClasses.every(h=>h.some(s=>(s&a)===s));
if(![...L,...R].every(ok))throw Error("peak");

const peak=[...L,...R], memo=new Map();
function depth(s){if(memo.has(s))return memo.get(s);
  const u=U.filter((x,i)=>!(s&bit[i]));
  let g=u.slice(1).map((x,i)=>x-u[i]), k=0;
  while(g.some(x=>x>1)){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));k++}
  memo.set(s,k);return k;
}
let wheel=new Set([0n]);for(const p of P.filter(p=>p>2&&p<=89)){
 const T=Array.from({length:p},(_,i)=>mask(U.filter(x=>x%p===i))).filter(t=>!(t&N)&&count(t)<=10);
 const v=new Set();for(const a of wheel)for(const b of T)if(count(a|b)<=10)v.add(a|b);
 wheel=v;
}
console.log({wheel:[8,9,10].map(k=>[...wheel].filter(a=>count(a)===k).length)});


function ext(W,p){const A=Array.from({length:p},(_,i)=>mask(U.filter(x=>x%p===i))).filter(t=>!(t&N)&&count(t)<=10);
const out=new Map();for(const a of W)for(const b of A){const c=a|b;if(count(c)<=10)out.set(c.toString(16),c)}return [...out.values()];}
function parts(W){const idx=new Map(W.map((x,i)=>[x.toString(16),i])),par=W.map((_,i)=>i),key=new Map();
 function f(i){while(i!==par[i])i=par[i]=par[par[i]];return i}function join(i,j){par[f(i)]=f(j)}
 for(let i=0;i<W.length;i++){let z=W[i];while(z){const x=z&-z;z^=x;const b=(W[i]^x).toString(16);
 const j=idx.get(b);if(j!==undefined)join(i,j);const l=key.get(b);if(l!==undefined)join(i,l);else key.set(b,i);}}
 const g={};for(const p of peak){const v=f(idx.get(p.toString(16)));g[v]=(g[v]||0)+1}return Object.values(g).sort((a,b)=>a-b);
}

function route(W,T){
 W=W.filter(s=>depth(s)<=T); const outside=new Set(W.map(x=>x.toString(16))), back=new Map(),tab=new Map(),Q=[];
 for(const a of W){let z=a;while(z){const x=z&-z;z^=x;const k=(a^x).toString(16);if(!tab.has(k))tab.set(k,[]);tab.get(k).push(a);}}
 for(const a of L){Q.push(a);back.set(a.toString(16),null);}
 function ins(a,b){const k=b.toString(16);if(outside.has(k)&&!back.has(k)){back.set(k,a);Q.push(b);}}
 for(let i=0;i<Q.length;i++){const a=Q[i];if(R.includes(a)){const P=[];for(let t=a;t!==null;t=back.get(t.toString(16)))P.push(decode(t));return P.reverse();}
 let z=a;while(z){const x=z&-z;z^=x;const b=a^x;ins(a,b);for(const t of (tab.get(b.toString(16))??[]))ins(a,t);}
 for(const b of (tab.get(a.toString(16))??[]))ins(a,b);
 }return null;
}
const w127=ext([...wheel],127);const ans=[];
for(const p of [103,109]){const W=ext(w127,p);for(const T of [13,14,15,16,30]){const r=route(W,T);if(r){ans.push([p,T,r]);break;}}}
console.log(ans);
const base=[...wheel], q=[97,101,103,107,109,113];
let C=base;
for(const p of q)C=ext(C,p);
if(C.length!==46771||parts(C).join()!=="5,26"||!C.every(s=>!ok(s)===false))throw Error("113# cut");
const C127=ext(C,127);
if(C127.length!==57291||parts(C127).join()!=="31")throw Error("127# join");
if(parts(w127).join()!=="5,26")throw Error("single prime");
const joining=q.filter(p=>parts(ext(w127,p)).join()==="31");
if(joining.join()!=="103,109")throw Error("two-prime census");
if(ans.map(([p,T,r])=>[p,T,r.length-1].join()).join(";")!=="103,13,5;109,14,7"||route(ext(w127,109),30).length!==8) throw Error("route frontier");
console.log({joining});
```
