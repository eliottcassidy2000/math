/* Brute checks of the affine + interval cap-two reduction. */
function run(){
function parity(x){let v=0;while(x){v^=1;x&=x-1;}return v;}
function elimin(n,eq){
 const basis=Array(n).fill(null);let rank=0;
 for(let [a,b] of eq){
  while(a){const j=31-Math.clz32(a);if(!basis[j]){basis[j]=[a,b];rank++;break;}a^=basis[j][0];b^=basis[j][1];}
  if(!a&&b)return -1;
 }
 return rank;
}
function prepare(n){
 const cells=[];for(let t=0;t<n;t++)for(let l=0;l+t<n;l++){
  let mask=0;for(let j=0;j<=t;j++)if((j&t)===j)mask|=1<<(l+j);
  const u=l+t,span=((1<<(u-l+1))-1)<<l;cells.push({l,u,mask,span});
 }
 const tables=[];
 for(let v=0;v<3**n;v++){
  const z=[];let k=v;for(let i=0;i<n;i++){z.push(k%3);k=(k/3)|0;}
  let row=z.slice(),flat=[];
  while(row.length){flat.push(...row);row=row.slice(1).map((a,i)=>Math.abs(a-row[i]));}
  tables.push(flat);
 }
 return {cells,tables};
}
function screen(n,cells,pins){
 const f=[],g=[];
 for(let [i,v] of pins){
  const {l,u,mask}=cells[i];f.push([mask,v%2]);
  if(v===2)for(let j=l;j<=u;j++)f.push([1<<j,0]);
  if(v!==1)g.push({l,u,mask,b:v===2?1:0});
 }
 const bad=(l,u)=>elimin(n,g.filter(e=>e.l>=l&&e.u<=u).map(e=>[e.mask,e.b]))<0;
 const min=[];let r=0;
 for(let l=0;l<n;l++){
  r=Math.max(r,l);while(r<n&&!bad(l,r))r++;
  if(r===n)break;
  if(min.length&&min.at(-1)[1]===r)min.pop();
  min.push([l,r]);
 }
 for(let l=0;l<n;l++)for(let r=l;r<n;r++){
  if(bad(l,r)!==min.some(([a,b])=>a>=l&&b<=r))throw Error("minimal intervals");
 }
 const clauses=min.map(([l,u])=>((1<<(u-l+1))-1)<<l);
 let count=0;
 for(let p=0;p<1<<n;p++){
  if(f.some(([mask,b])=>parity(p&mask)!==b)||clauses.some(mask=>!(p&mask)))continue;
  const q=g.filter(({l,u})=>!(p&(((1<<(u-l+1))-1)<<l))).map(e=>[e.mask,e.b]);
  const rank=elimin(n,q); if(rank<0)throw Error("clause unsound");
  count+=2**(n-(p.toString(2).match(/1/g)??[]).length-rank);
 }
 return {count,min};
}
let seed=29341;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
let count=0,feasible=0,taboo=0,first=null;
for(let n=1;n<=7;n++){
 const {cells,tables}=prepare(n);
 for(let k=0;k<1800;k++){
  const m=rng(Math.min(cells.length,10)+1),ix=new Set();
  while(ix.size<m)ix.add(rng(cells.length));
  const target=tables[rng(tables.length)],sure=rng(2);
  const pins=[...ix].map(i=>[i,sure?target[i]:rng(3)]);
  const ans=screen(n,cells,pins),truth=tables.reduce((acc,t)=>acc+Number(pins.every(([i,a])=>t[i]===a)),0);
  if(ans.count!==truth)throw Error(JSON.stringify({pins,n,ans,truth}));
  count++;if(truth)feasible++;if(ans.min.length){taboo++;first??={n,pins,ans};}
 }
}
const a=prepare(3);const example=screen(3,a.cells,[[0,2],[2,0],[5,0]]);
return {count,feasible,taboo,example,first};
}

console.log(JSON.stringify(run(),null,2));
