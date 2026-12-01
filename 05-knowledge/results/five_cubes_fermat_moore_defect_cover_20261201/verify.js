const assert=x=>{if(!x)throw Error("assertion failed")};
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]];
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const dot=(a,b)=>a.map((x,i)=>mul(x,b[i])).reduce(add,[0,0]);
const V=[];
for(const a of [-1,1])for(const b of [-1,1])V.push([[1,0],[a,0],[b,0]]);
for(const s of [-1,1]){
 V.push([[0,0],[-1,1],[0,s]], [[-1,1],[0,s],[0,0]], [[0,1],[0,0],[-s,s]]);
}
assert(V.length===10&&V.every(v=>eq(dot(v,v),[3,0])));
const all=V.map((_,i)=>i);
const choose=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(t=>[x,...t]));
const normDot=(i,j)=>{let x=dot(V[i],V[j]);return mul(x,x)};
const cubes=choose(all,4).filter(c=>choose(c,2).every(([i,j])=>eq(normDot(i,j),[1,0])));
assert(cubes.length===5);
function* permutations(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(const b of permutations(a.filter((_,j)=>j!==i)))yield [a[i],...b]}
for(const C of cubes){
 assert([...permutations(C)].some(P=>Array.from({length:16},(_,i)=>i).some(mask=>choose([0,1,2,3],2).every(([i,j])=>{
   const x=dot(V[P[i]],V[P[j]]), s=((mask>>i)&1)===((mask>>j)&1)?1:-1;
   return eq(x.map(y=>s*y),dot(V[cubes[0][i]],V[cubes[0][j]]));
 }))));
}
const labels=V.map((_,i)=>cubes.flatMap((c,j)=>c.includes(i)?[j]:[]));
assert(labels.every(s=>s.length===2)&&new Set(labels.map(s=>s.join())).size===10);
assert(choose(all,2).every(([i,j])=>eq(normDot(i,j),labels[i].some(x=>labels[j].includes(x))?[1,0]:[5,0])));
function compute(c){
 const N=BigInt((57-c)*56);
 const out=[];
 for(let a=c+1;a<=56-c;a++){
  const u=BigInt(Math.max(236*a-12*a*a,a*a+1,a===1?254:0));
  if(u>N)continue;
  const x=BigInt(a)*u*(BigInt(106-c)*N-BigInt(49-c)*u);
  const y=4n*N*BigInt(56-c+a);
  out.push([Number((x+y-1n)/y),a,Number(u)]);
 }
 return out.sort((a,b)=>a[0]-b[0])[0];
}
assert([0,1,2,3,4,5].map(c=>compute(c)[0]).join()==='114,367,749,1208,1711,2231');
assert(Math.min(...Array.from({length:28},(_,c)=>compute(c)[0]))===114);
assert(Array.from({length:7},(_,i)=>i+1).every(q=>57-q>1+q*(q-1) && 56-q*(q-1)>0));
console.log({cubes,labels,bounds:[0,1,2,3,4,5].map(compute)});
