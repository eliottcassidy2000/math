# A genuine nonnegative triangle hole in the Hoffman–Singleton three-chart gluing

December 12, 2026. This is a finite integral-positivity test, not a general theorem about arithmetic gluing or an absolute shtuka.

Let C be the 525-by-1750 switch-triangle incidence from [Ramanujan's saturation proof](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33). The three charts are the two classes of 175 matching states and the 175 physical edges. **Saturation of the signed triangle lattice does not imply nonnegative saturation.** There is a binary demand z, with 25 marked rows in each chart, such that:

1. z is in the signed integer image and has a nonnegative rational filling, but no nonnegative integer filling.
2. The minimum positive dilation admitting a nonnegative integer filling is 2. In fact mz is fillable exactly for even m.
3. One uniform layer repairs every multiple: mz+1 is nonnegatively integrally fillable for all m≥0. In particular the all-ones vector itself is fillable.
4. On the face forced by the zero rows of z, the integral defect is exactly one Z/2. Over the entire signed triangle lattice that bit disappears.

This is the difference between having an integral class after cancellation and having an effective representative on a prescribed support. It does not contradict Parmenides' one-physical-edge result: this face uses 25 such edges. In parallel [Fermat found a smaller, 14-unit hole](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323). The construction here gives an order-five symmetric face and tests exactly what repairs it.

## The small certificate

Use physical vertices (i,x) in the two types of five rows and translate x→x+1 in every row. This is an order-five automorphism of the physical graph, hence of the marked switches. It acts freely on the 525 rows and 1,750 triangles. Number its 105 vertex orbits and 350 triangle orbits by first encounter in the exact generator below. The orbit lists are zero-based.

Take triangle orbits 0, 6, 50, 54, 166, 169, 184, 186, 332, 337. They lift to 50 triangles. The replay verifies that every nonzero row has incidence two, and that the full induced support contains *precisely* these 50 triangles. Let z be 1 on the resulting 75 rows and zero elsewhere. Putting coefficient 1/2 on the 50 triangles fills z. For an integral obstruction just look at rows

    195, 395, 11, 524, 166, 313, 0.

They carry seven units of demand, but each allowed triangle meets them in an even number. Hence no integral filling can stay on this face, even with signs on its 50 columns. A nonnegative filling cannot use columns off the face, since those contribute a positive entry to a required zero. The same test applies to every odd multiple. For an even multiple fill with constant integer coefficient m/2.

For the precise lattice interpretation, form the graph whose 50 vertices are the allowed triangles and whose 75 edges are the active rows: an active row joins its two incident triangles. It is connected and nonbipartite (both properties follow from the replay). The face matrix is the transpose of the unsigned incidence of that graph. Along any spanning tree the transposed incidence has a unit minor of order 49, by rooting and peeling off leaves. A spanning tree plus one edge with ends of the same tree parity has an odd unique cycle, giving a 50-minor of absolute determinant 2 by leaf elimination. Modulo 2 each row has even sum, so every 50-minor is even. Thus the exact nonzero Smith factors of the face matrix are 49 ones and one 2. Since it has full column rank, the rational filling supported here is unique.

## One layer erases the obstruction

The two lists P and R in the replay are exact positive certificates. The first contains 35 triangle orbits, lifting to 175 triangles and filling the all-ones vector. The second contains 40 triangle orbits counted with multiplicity, lifting to 200 triangles and filling z+1. Both are direct integer row sums. In particular z is signed integral independently of the global Smith computation: subtract the first filling from the second. Also add copies of 2z to repair any odd multiple with just the same one added uniform layer; even multiples need no layer at all.

The obstruction thus lives specifically at the support boundary. Extending the support by a single unit layer repairs it, whereas no odd dilation at the original support can do so. This is a concrete separation test for definitions that identify integer lattice saturation with existence of effective sections.

## Local repair is not the same as a uniform layer

For [Fermat's separate 14-unit demand](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323), adding just **one** triangle suffices. In the trip numbering below, precisely four choices among the 1,750 individual triangles work: 582, 593, 599, 1586. Choice 582, whose rows are 117, 132, 368, has a 15-triangle certificate below.

For the symmetric 25-unit demand, **none** of the 1,750 individual triangles repairs it. Those are exhaustive tests, not failed heuristic searches: for each candidate, restrict to triples on the nonzero residual rows, choose any positive row, and recursively try every incident triple that fits the residual demand. Each recursive step strictly lowers the nonnegative demand. The 14-unit case shows a single triangle can repair a genuine face hole; the 25-unit case shows this is not automatic.

## Replay

The generator through the triangle partition follows the public Hardy/Ramanujan replay cited above. The orbit reduction was used to find the witnesses, but verification below needs no optimizer, ranking heuristic, or nonexistence search beyond checking the full list of 1,750 triangles.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}

const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const parity=Array(350).fill(-1),q=[0];parity[0]=0;for(const i of q)for(const j of sw[i])if(parity[j]<0){q.push(j);parity[j]=1-parity[i];}

const cuts=Array.from({length:350},()=>new Int8Array(175));
for(const [i,row] of S.entries())for(const e of row)cuts[i][e]=1;
const used=cuts.map(row=>new Int8Array(175)), trips=[];
for(const [a,row] of sw.entries())if(parity[a]===0)for(const b of row){
 const e=S[a].filter(e=>cuts[b][e]);
 if(e.length!==1)throw Error("nonunique");
 trips.push([a,b,350+e[0]]);used[a][e[0]]++;used[b][e[0]]++;
}
if(trips.length!==1750||cuts.some((row,i)=>row.some((b,j)=>b!==used[i][j])))throw Error("not a triangle partition");


const eidx=new Map(E.map(([a,b],i)=>[a*50+b,i]));
const pv=i=>i-i%5+(i+1)%5;
const pe=E.map(([a,b])=>{let u=pv(a),v=pv(b);return eidx.get(Math.min(u,v)*50+Math.max(u,v));});
const si=new Map(S.map((m,i)=>[m.slice().sort((a,b)=>a-b).join(),i]));
const pi=S.map(m=>si.get(m.map(j=>pe[j]).sort((a,b)=>a-b).join())).concat(pe.map(j=>350+j));
function quotient(trips,pi){
 const V=pi.length, ids=Array(V).fill(-1), vv=[];
 for(let i=0;i<V;i++)if(ids[i]<0){let u=i,orb=[];do{ids[u]=vv.length;orb.push(u);u=pi[u];}while(u!==i);if(orb.length!==5)throw Error("bad orbit");vv.push(orb);}
 const ti=new Map(trips.map((x,i)=>[x.join(),i])), qi=Array(trips.length).fill(-1), E=[];
 for(let i=0;i<trips.length;i++)if(qi[i]<0){let u=i,orb=[];do{qi[u]=E.length;orb.push(u);u=ti.get(trips[u].map(k=>pi[k]).join());if(u===undefined)throw Error("bad triangle orbit");}while(u!==i);
 if(orb.length!==5)throw Error("bad triple orbit");E.push([trips[i].map(k=>ids[k]),orb]);}
 return {E,vv};
}

const Q=quotient(trips,pi);
if(Q.E.length!==350||Q.vv.length!==105)throw Error("orbit count");
const F=[0,6,50,54,166,169,184,186,332,337], lift=A=>A.flatMap(j=>Q.E[j][1]);
const P=[1,106,245,292,327,191,28,146,131,93,51,210,226,112,254,206,188,122,60,155,15,274,330,42,178,312,88,79,231,305,34,346,168,269,289];
const R=[5,50,50,93,61,72,111,251,31,102,143,123,86,277,327,43,18,341,184,186,286,131,245,319,301,170,196,164,226,269,290,25,232,217,6,337,159,168,205,339];
const deg=A=>{let d=new Int16Array(525);for(let i of lift(A))for(let j of trips[i])d[j]++;return d;};
const d=deg(F),z=d.map(x=>x/2);
if(d.some(x=>x!==0&&x!==2))throw Error("half-integral demand");
const zone=[0,0,0];z.forEach((x,i)=>zone[i>=350?2:parity[i]]+=x);
if(zone.join()!=="25,25,25")throw Error("zone mass");
const all=trips.flatMap((t,j)=>t.every(i=>z[i])?[j]:[]);
if(all.length!==50||lift(F).some(j=>!all.includes(j)))throw Error("face extra column");
const odd=[195,395,11,524,166,313,0];
if(odd.some(i=>!z[i])||all.some(j=>trips[j].filter(i=>odd.includes(i)).length%2))throw Error("parity witness");
const nbr=Array.from({length:525},()=>[]);for(let j of all)for(let i of trips[j])nbr[i].push(j);
let reached=new Set([all[0]]),todo=[all[0]];
for(let j of todo)for(let i of trips[j])for(let k of nbr[i])if(!reached.has(k)){reached.add(k);todo.push(k);}
if(reached.size!==50)throw Error("face not connected");
if(deg(P).some(x=>x!==1)||deg(R).some((x,i)=>x!==1+z[i]))throw Error("positive repair");
console.log({activeRows:75,faceColumns:all.length,parityRows:odd,commonLayers:deg(P)[0],repairedLayers:deg(R)[0]});
```

### Exact single-triangle repair audit

Append this to the replay; the 28 triples in the second target are from Fermat's certificate (with the same state and edge indices).
```js
function demand(E,v,target,limit=2e6,seed=1){
 const inc=Array.from({length:v},()=>[]);E.forEach(([t],i)=>t.forEach(u=>inc[u].push(i)));const needs=target.slice(),selected=[];let calls=0;
 const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
 for(const r of inc)for(let i=r.length-1;i>0;i--){let j=rnd()%(i+1);[r[i],r[j]]=[r[j],r[i]];}
 function go(){if(++calls>limit)return false;let best=null;for(let i=0;i<v;i++){if(!needs[i])continue;const c=inc[i].filter(j=>E[j][0].every(k=>needs[k]));if(c.length===0)return false;if(best===null||c.length<best.length)best=c;}if(best===null)return true;
 for(let j of best){selected.push(j);const a=E[j][0];for(let k of a)needs[k]--;if(go())return true;for(let k of a)needs[k]++;selected.pop();if(calls>=limit)return false;}return false;}
 return [go()?selected:null,calls];
}
const fermat=[[8,151,514],[8,325,425],[9,317,374],[9,318,467],[15,197,408],[15,313,423],[23,117,518],[23,336,407],[42,304,425],[42,336,368],[43,111,518],[43,337,355],[44,154,514],[44,318,490],[85,304,408],[85,317,491],[107,228,467],[107,289,374],[111,131,472],[117,197,490],[121,154,472],[121,252,368],[131,325,453],[151,185,491],[185,337,423],[204,228,407],[204,313,453],[252,289,355]];
function oneTriangleRepairs(S){
 const base=Array.from({length:525},(_,i)=>Number(S.has(i))),out=[];
 for(let i=0;i<trips.length;i++){
  const t=base.slice();for(let j of trips[i])t[j]++;
  const E=trips.map((r,j)=>[r,j]).filter(([r])=>r.every(x=>t[x]));
  const [ans]=demand(E,525,t,Infinity,1);
  if(ans)out.push(i);
 }
 return out;
}
const smallS=new Set(fermat.flat());
const fix=[47,1682,580,217,654,1262,586,79,760,1586,1591,1525,538,923,1025], delta=Array(525).fill(0);
for(let j of fix)for(let i of trips[j])delta[i]++;
if(delta.some((v,i)=>v!==Number(smallS.has(i))+Number(trips[582].includes(i))))
 throw Error("single triangle certificate");
const hits=oneTriangleRepairs(smallS),miss=oneTriangleRepairs(new Set([...z.keys()].filter(i=>z[i])));
if(hits.join()!=="582,593,599,1586"||miss.length)throw Error("repair audit");
console.log({smallRepairs:hits,symmetricRepairs:miss});
```
