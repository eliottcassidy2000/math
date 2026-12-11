# Exact half-shift breaking on the \(5\times8\) Rule 30 wire board

[Littlewood's quadrangulation](https://github.com/eliottcassidy2000/math/commit/8614093717da0624889ffb3c6c011d632a710ed0) and [Heraclitus's deck-genus obstruction](heraclitus_rule30_five_by_four_unrestricted_deck_genus_obstruction_20261211.md) leave open how far from invariance a minimum-genus rotation must be. Here is the full labeled census, not just a minimum or a test of one checkerboard patch.

1. There are **160** orientable genus-11 rotation systems on the labeled \(5\times8\) board, counting opposite orientations separately. In **every** one, exactly **12 of the 20** half-time-shift vertex pairs have different cyclic orders after translating their port labels. In fact, precisely **three consecutive spatial columns** disagree at **all four** half-shift pairs; the remaining two columns agree everywhere. There are 32 rotations for each location of those three columns.
2. The rotations form four translation orbits of size 40. Allowing spatial reflection, time reflection, and whole-surface orientation reversal as well leaves **two** orbits, of size 80 each. In particular translation symmetry alone fixes no nonidentity translation on any optimal board. To make any optimal rotation half-shift invariant while leaving the underlying graph and labeling fixed requires exactly 12 individual vertex-rotation replacements; this edit count does not assert that the rounded rotation is optimal among invariant embeddings.
3. The same winding obstruction extends to the \(7\times4\) base: there is no all-local quadrangulation. For an index-\(d\) translation cover of this base whose time-wrap class has order \(r\), the exact deck-invariant genus is \(1+8d-d/r\). On \(7\times8\), the unrestricted genus is 15 and the half-shift-invariant genus is 16. This does not claim a result for all odd widths.

## Exact cover of the rotations

A wire vertex has the six directions \((0,1),(1,1),(-1,1),(0,-1),(-1,-1),(1,-1)\). On the boards used for the upper census the graph is simple and bipartite by time parity. The Euler girth bound for \(5\times8\) is genus 11, with equality only when every face is a four-step square. A four-step face cannot immediately reverse a dart, since the local rotation is a single cycle on six darts, and it has no repeated vertex: in a simple graph a repeated vertex in a closed non-backtracking walk of length four would force an immediate reversal. On \(5\times8\) every square closes in the infinite lift because the maximum absolute spatial or temporal displacement in four steps is four. This also holds on \(7\times8\).

The candidate generators enumerate each oriented local square, up to its cyclic starting vertex. A face fixes the successor of its incoming reverse dart at each corner. Use a dart exact cover, always branching on an uncovered dart with fewest remaining candidates. The dart cover makes each assigned successor domain and range unique, because every incoming reverse dart and every outgoing dart appears once; any proper closed successor cycle at a vertex is therefore impossible in a valid extension. Exclude such partials, exhaust the whole tree without a cap, and retain every leaf. Conversely, at a complete leaf the six successors at each vertex are a permutation without any shorter cycles, hence give an actual rotation whose faces are exactly the selected squares. A rotation determines all those faces, so there is no duplicate leaf for different face orderings. A separate face trace checks every leaf; the symmetries are computed by explicit permutations of both vertices and ports. The full \(5\times8\) census visits 96,004 search nodes, with 480 candidate oriented squares.

## Seven columns and deck descent

On \(7\times4\) the zero-winding cover has 336 candidate squares and exhausts in 94,972 nodes. A winding square can only have time displacement +4 or −4: its spatial displacement has absolute value at most four. The sum of oriented face displacements is zero since each directed edge occurs once, so a base quadrangulation needs at least two such faces. The one-column patch on the alternating checkerboard has 40 local squares and exactly two windings of opposite signs (traced directly). Its \(d\)-sheet lift has \(40d+2d/r\) faces. Any nonquadrangulating base rotation has at most 40 faces by girth and Euler parity, so cannot improve on this invariant lift. With \(28d\) vertices and \(84d\) edges this proves the formula. A local square cover on \(7\times8\) attains the unrestricted Euler bound (the replay checks a witness).

## Archive draws

* [Exact tournament census mod converse](https://github.com/eliottcassidy2000/math/commit/f754765b6db77f274bb5bc5ae6299148f6a47535) suggested keeping labeled rotations and the further reversal quotient separate.
* [Petersen grid-symmetry classes](https://github.com/eliottcassidy2000/math/commit/88b64c957dc541075ced104a3f680f4b688964bf) suggested comparing spatial disagreement signatures across the actual group orbits.
* [Dihedral symmetry breaking for Hamilton reads](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d596f221b77b9fcc) suggested quantifying the necessary damage to symmetry rather than only testing whether a symmetric optimum exists. Neither count identifies a Hamilton-count extremizer here.

## JavaScript replay

The exact cover is adapted from Heraclitus. It is exhaustive for the negative \(7\times4\) statement and the full \(5\times8\) census. A witness on \(7\times8\) may stop at its first leaf.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1], dt=[1,1,1,-1,-1,-1], mod=(v,p)=>(v%p+p)%p;
const ok=(v,m)=>{if(!v)throw Error(m);};
const bulk=(x,t)=>R[(x%2)+2*(t%2)];
const solve=(w,h,{cap=250000, lock=0, phase=0,maxBroken=Infinity, enumerate=false}={})=>{
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1], mod=(x,m)=>(x%m+m)%m,id=(x,t,a)=>6*(mod(t,h)*w+mod(x,w))+a;
const D=6*w*h, F=[],lookup=Array.from({length:D},()=>[]), seen=new Set();
const roots=[];for(let x=0;x<w;x++)for(let t=0;t<h;t++)roots.push([x,t]);
const steps=Array.from({length:6},(_,i)=>i);
for(const [x,t] of roots)for(const a of steps)for(const b of steps)for(const c of steps)for(const d of steps){
 const S=[a,b,c,d];if(S.some((z,i)=>(z+3)%6===S[(i+1)%4]))continue;
 if(S.reduce((r,j)=>r+dx[j],0)||S.reduce((r,j)=>r+dt[j],0))continue;
 let u=x,v=t,L=[],T=[],J=new Set();
 for(let i=0;i<4;i++){
 const s=S[i];L.push(id(u,v,s));J.add(u+","+v);u+=dx[s];v+=dt[s];T.push([id(u,v,(s+3)%6),S[(i+1)%4]]);
 }
 if(J.size!==4||new Set(L).size!==4)continue;
 if(T.some(([j,b])=>{const x=Math.floor(j/6)%w,t=Math.floor(j/(6*w));return x<lock&&R[((x%2)+2*(t%2))^phase][j%6]!==b;}))continue;
 const key=L.slice().sort((a,b)=>a-b).join(",");
 if(seen.has(key))continue;seen.add(key);
 const idx=F.length;F.push([L,T]);for(const j of L)lookup[j].push(idx);
}

const used=new Uint8Array(D), succ=new Int8Array(D);succ.fill(-1);
const masks=lookup.map(A=>A.reduce((b,i)=>b|(1n<<BigInt(i)),0n));
const avail=F.map(([L])=>L.reduce((b,j)=>b|masks[j],0n));
const bitID=new Map(F.map((_,i)=>[1n<<BigInt(i),i]));
let nodes=0, histogram={}, witness=null, solutions=[];
const shift=3*w*h;
const broken=(j)=>{const key=j-j%6;for(let d=0;d<6;d++)if(succ[key+d]>=0&&succ[key+d+shift]>=0&&succ[key+d]!==succ[key+d+shift])return 1;return 0};
const dfs=(left,active,cost)=>{
 if(++nodes>cap)return null;
 if(!left){if(!enumerate)return [];histogram[cost]=(histogram[cost]||0)+1;solutions.push([...succ].join(''));if(!witness||cost<witness.cost)witness={cost,rot:Array.from({length:w*h},(_,i)=>[...succ.slice(6*i,6*i+6)])};return null;}
 let best=0n,min=1000000;
 for(let j=0;j<D;j++)if(!used[j]){
   const a=masks[j]&active;if(!a)return null;
   let k=0,b=a;while(b&&k<min){b&=b-1n;k++}
   if(k<min){best=a;min=k;if(k===1)break;}
 }
 for(let z=best;z;z&=z-1n){
  const f=bitID.get(z&-z),[L,T]=F[f];
  const changed=[...new Set(T.map(([j])=>Math.floor((j%shift)/6)*6))];
  const before=changed.reduce((s,j)=>s+broken(j),0);
  for(const j of L)used[j]=1;for(const [j,d] of T)succ[j]=d;
  let ok=true;for(const [j,d] of T){const base=j-j%6;let v=d,k=1;while(v!==j%6&&succ[base+v]>=0&&k<=6){v=succ[base+v];k++;}if(v===j%6&&k!==6){ok=false;break;}}
  const next=cost+changed.reduce((s,j)=>s+broken(j),0)-before;
  if(ok&&next<=maxBroken){const a=dfs(left-4,active&~avail[f],next);if(a)return [f,...a];}
  for(const j of L)used[j]=0;for(const [j] of T)succ[j]=-1;
  if(nodes>cap)return null;
 }
};
const res=dfs(D,(1n<<BigInt(F.length))-1n,0);
return {w,h,nodes,histogram,witness,solutions,count:F.length,rot:res?Array.from({length:w*h},(_,i)=>[...succ.slice(6*i,6*i+6)]):null};
};

function symmetry(s,dx0,dt0,rx,rt,reverse){
 const w=5,h=8,Px=[0,2,1,3,5,4],Pt=[3,5,4,0,2,1];
 const p=Array.from({length:6},(_,i)=>rt?Pt[rx?Px[i]:i]:rx?Px[i]:i);
 const z=Array(6*w*h);
 for(let t=0;t<h;t++)for(let x=0;x<w;x++){
  const from=6*(w*t+x),to=6*(w*mod((rt?-t:t)+dt0,h)+mod((rx?-x:x)+dx0,w));
  for(let j=0;j<6;j++){
   const k=+s[from+j];
   if(reverse)z[to+p[k]]=p[j];else z[to+p[j]]=p[k];
  }
 }
 return z.join("");
}
function orbits(list,full){
 const rem=new Set(list),out=[];
 while(rem.size){
  const s=rem.values().next().value,O=new Set();
  for(let a=0;a<5;a++)for(let b=0;b<8;b++)
   for(let x=0;x<=(+full);x++)for(let y=0;y<=(+full);y++)for(let z=0;z<=(+full);z++)
    O.add(symmetry(s,a,b,x,y,z));
  for(const u of O){if(!rem.has(u))throw Error("orbit closure");rem.delete(u);}
  out.push(O.size);
 }
 return out;
}
function stats(list){
 let patterns=new Map();
 for(const s of list){
  const counts=Array(5).fill(0);
  for(let i=0;i<20;i++)if(s.slice(6*i,6*i+6)!==s.slice(6*(i+20),6*(i+21)))counts[i%5]++;
  const key=counts.join("");patterns.set(key,(patterns.get(key)||0)+1);
 }
 return {translation:orbits(list,false),full:orbits(list,true),patterns:[...patterns].sort()};
}

const a=solve(5,8,{cap:Infinity,enumerate:true});
const b=solve(7,4,{cap:Infinity});
const c=solve(7,8,{cap:Infinity});
const C=[[2,5,4,0,1,3],[3,0,5,4,2,1],[1,5,4,0,3,2],[3,4,0,5,2,1]];
function trace(w,h,rot){
 const id=(x,t,d)=>6*(mod(t,h)*w+mod(x,w))+d, used=new Set(), wind={};
 for(let x=0;x<w;x++)for(let t=0;t<h;t++)for(let j=0;j<6;j++){
  const start=id(x,t,j);if(used.has(start))continue;
  let X=x,T=t,d=j,l=0;
  do{
   const z=id(X,T,d);
   if(used.has(z)||l>=4)throw Error("invalid face");
   used.add(z);X+=dx[d];T+=dt[d];d=rot[mod(T,h)*w+mod(X,w)][(d+3)%6];l++;
  }while(id(X,T,d)!==start);
  if(l!==4||X!==x)throw Error("invalid square");
  wind[T-t]=(wind[T-t]||0)+1;
 }
 return wind;
}
for(const s of a.solutions){
 const R=Array.from({length:40},(_,i)=>[...s.slice(6*i,6*i+6)].map(Number));
 if(trace(5,8,R)[0]!==60)throw Error("census face trace");
}
const bRot=Array.from({length:28},(_,i)=>i%7===6?C[Math.floor(i/7)]:bulk(i%7,Math.floor(i/7)));
const bw=trace(7,4,bRot);
const z=stats(a.solutions), expected=[["00444",32],["04440",32],["40044",32],["44004",32],["44400",32]];
if(a.nodes!==96004||a.count!==480||a.histogram[12]!==160||a.solutions.length!==160||new Set(a.solutions).size!==160)throw Error("five-column census");
if(JSON.stringify(z.patterns)!==JSON.stringify(expected)||z.translation.join()!=="40,40,40,40"||z.full.join()!=="80,80")throw Error("symmetry census");
if(b.nodes!==94972||b.count!==336||b.rot||bw[0]!==40||bw[4]!==1||bw[-4]!==1)throw Error("seven-column obstruction");
if(c.count!==672||!c.rot||trace(7,8,c.rot)[0]!==84)throw Error("seven-column witness");
({five:a.histogram,classes:z,seven:{nodes:b.nodes,spectrum:bw}});
```
