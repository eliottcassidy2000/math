# Four deletions at the equal-ratio 3617 wheel cost nine foreign tiles

The [exact 1–3 deletion census](https://github.com/eliottcassidy2000/math/blob/41e3ca8907883fb9d4597d5311cad5e973e4738f/research/gilbreath-3617-exact-one-two-three-deletion-repairs.md) gives best repair costs 3, 5, 7. The next cost is **9**: every four-element deletion set needs at least nine foreign tiles, and the six-step rail at coordinates {6,12,18,24} attains nine. **The attaining deletion set is unique.** The deleted reference tiles may not be reinserted; all other reference tiles and the prefix stay fixed. This is a question about covers **above** the minimum. The [full equal-ratio uniqueness certificate](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md) already excludes all same-size rivals.

## Exhaustive reduction and sharp certificate

Use the eight named lanes and mod-452 coordinates of the cited census. A type i at address z hits lane j at z+S[i][j]. Delete four nonzero reference coordinates. A required cell is a cell in one of those four coordinates not supplied by the fixed prefix. For each such cell and each of the seven foreign types there is exactly one address that supplies it.

Join two deleted coordinates if their difference occurs between two shifts of a single foreign type. No foreign tile meets cells in different components. Consequently costs add on components; every disconnected four-set costs at least 10 by the smaller deletion bounds. For connected ones, grow from 0 by adjoining one neighbor, then identify translates by the least encoded anchor. There are 123,644 connected four-sets containing 0 and 30,911 translation shapes. For each shape the presence of coordinate zero invalidates that translate. Among valid translates with no coordinate touching a prefix mark, the answer is translation-invariant, so test only one. Test the 950,610 marked sets individually, deduplicating translates fixed by the shape's stabilizer. The enumeration includes all clean shapes and all marked sets, rather than assuming that the short rail is the only plausible shape.

For a fixed set, represent each foreign tile by its mask on the required cells. Equal masks are interchangeable and strict submasks may be discarded: a covering family replacing a submask by a larger mask never costs more. One must still charge a singleton for each isolated cell. The bounded cover recursion picks a remaining cell and tries each retained mask hitting it. The sum of the largest available footprints is a necessary initial test; within the recursion the maximum current footprint bounds how many remaining cells the remaining tiles can hit. Neither test presumes disjointness. Running the recursion with budget nine returns exactly one marked set, {6,12,18,24}, at cost nine, and no clean set.

The attaining nine foreign (type, address) pairs are (5,6), (1,15), (5,12), (1,21), (5,18), (1,27), (5,24), (1,33), (6,278). These are also the fourth case of the [longer six-step rail](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md). The new lower bound is global over the choice of four deleted tiles, not merely the rail. No claim is made about actual consecutive-prime gaps.

## Replay

Run the following JavaScript. The bit mask for 32 cells is explicitly all 32 bits, not the result of shifting by 32 in JavaScript.

```js

const N=452,E=[0,18,1,36,2085,19,2055,54].sort((x,y)=>x%8-y%8);
const mod=x=>((x%N)+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
const Q=[...new Set(F.flat())], D=[...new Set(S.flatMap(s=>s.flatMap(x=>s.map(y=>mod(x-y)))))].filter(x=>x);
const visited=new Set();let level=[[0]];
for(let n=2;n<=4;n++){
 const next=new Map();
 for(const L of level)for(const x of L)for(const d of D){
  const v=mod(x+d);if(L.includes(v))continue;
  const a=[...L,v].sort((x,y)=>x-y);
  const z=a.reduce((m,x)=>N*m+x,0);if(!next.has(z))next.set(z,a);
 }
 level=[...next.values()];
}
const shapes=new Map();
for(const a of level){
 const key=Math.min(...a.map(x=>a.map(y=>mod(y-x)).sort((x,y)=>x-y).reduce((m,z)=>N*m+z,0)));
 if(!shapes.has(key))shapes.set(key,a);
}
if(level.length!==123644||shapes.size!==30911)throw Error("shape count");
const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const live=new Int32Array(7*N),buf=new Uint16Array(224);
const cap=9;
function solve(R){
 let n=0,t=0;
 for(const x of R)for(let j=0;j<8;j++)if(!F[j].includes(x)){
  const b=1<<n++;
  for(let i=0;i<7;i++){const z=i*N+mod(x-S[i][j]);if(!live[z])buf[t++]=z;live[z]|=b;}
 }
 const all=n===32?-1:(1<<n)-1;
 const old=[];let union=0,max=0,top=Array(9).fill(0);
 for(let i=0;i<t;i++){
  const z=buf[i],m=live[z],w=pc(m);live[z]=0;top[w]++;
  if(w>1){old.push([m,z,w]);union|=m;}
 }
 const k=pc(all^union); let need=n-k,budget=cap-k;
 if(budget<0)return null;
 let maxSum=0,b=budget;
 for(let i=8;i>=2;i--){const j=Math.min(top[i],b);maxSum+=j*i;b-=j;}
 if(maxSum+b<need)return null;
 const ms=[...new Map(old.map(([m,z,w])=>[m,[m,z,w]])).values()].sort((a,b)=>b[2]-a[2]);
 const keep=[];
 for(const [m,z,w] of ms)if(!keep.some(([u])=>(m&u)===m))keep.push([m,z]);
 let isolated=all^union;
 for(let z=isolated;z;z&=z-1){
  const i=31-Math.clz32(z&-z);let q=0;
  for(const x of R)for(let j=0;j<8;j++)if(!F[j].includes(x)){if(q===i)keep.push([1<<i,mod(x-S[0][j])]);q++;}
 }
 const opts=Array.from({length:n},(_,i)=>keep.filter(([m])=>m&(1<<i)));
 let best=cap+1,wit=null;
 const memo=new Map(),seq=[];
 function visit(rem){
  if(!rem){best=seq.length;wit=seq.slice();return;}
  const k=seq.length;if(k>=best-1||(memo.get(rem)??99)<=k)return;
  memo.set(rem,k);
  let max=0,opts2;
  for(let z=rem;z;z&=z-1){
   const o=opts[31-Math.clz32(z&-z)]; 
   if(!opts2||o.length<opts2.length)opts2=o;
   for(const [m] of o)max=Math.max(max,pc(m&rem));
  }
  if(pc(rem)>(best-k-1)*max)return;
  const q=opts2.map(([m,z])=>[m,z,pc(m&rem)]).sort((a,b)=>b[2]-a[2]);
  for(const [m,z,w] of q){if(pc(rem)-w>(best-k-2)*max)continue;seq.push(z);visit(rem&~m);seq.pop();}
 }
 visit(all);
 return wit?{v:best,wit}:null;
}
let unique=0,H={},Hclean={}, ex=[], other=0;
function add(h,v,n){h[v]=(h[v]||0)+n;}
for(const shape of shapes.values()){
 const stable=shape.filter(z=>shape.every(x=>shape.includes(mod(x+z)))).length;
 const bad=new Set(shape.map(x=>mod(-x)));
 const dirty=new Set(Q.flatMap(q=>shape.map(x=>mod(q-x))).filter(t=>!bad.has(t)));
 const t=Array.from({length:N},(_,i)=>i).find(t=>!bad.has(t)&&!dirty.has(t));
 if(t!==undefined){const v=solve(shape.map(x=>mod(x+t)));if(v)add(Hclean,v.v,(N-bad.size-dirty.size)/stable);}
 const shseen=new Set();
 for(const t of dirty){
  const R=shape.map(x=>mod(x+t)).sort((x,y)=>x-y), key=R.join(',');
  if(shseen.has(key))continue;shseen.add(key);unique++;
  const v=solve(R);if(v){add(H,v.v,1);if(ex.length<30)ex.push({R,...v});}
 }
}
if(unique!==950610||JSON.stringify(H)!=='{"9":1}'||Object.keys(Hclean).length||ex[0]?.R.join()!=="6,12,18,24")throw Error("sharp census");
const r=[6,12,18,24], bank=[[5,6],[1,15],[5,12],[1,21],[5,18],[1,27],[5,24],[1,33],[6,278]];
if(r.some(x=>F.some((f,j)=>!f.includes(x)&&!bank.some(([i,z])=>mod(z+S[i][j])===x))))throw Error("upper bound");
console.log("exact minimum 9");

```
