function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
function permutations(a){if(!a.length)return [[]];return a.flatMap((v,i)=>permutations(a.filter((_,j)=>i!==j)).map(w=>[v,...w]));}
function spectrum(a){
 const m=a.length, ds=[]; for(let d=1;d<=m;d++)if(m%d===0)ds.push(d);
 const mass=new Map(), out=[];
 for(const d of ds){
  const c=Array(d).fill(0);for(let k=0;k<m;k++)c[k%d]+=a[k];
  let v=d*c.reduce((x,y)=>x+y*y,0);
  for(const [t,w] of mass)if(d%t===0)v-=w;
  mass.set(d,v);if(v>0&&d>1)out.push(d);
 }
 return out;
}
let cases=0,words=0,stations=0;
function test(cells){
 const c=cells.length, folded=cells.some(a=>a[2]),m=cells.reduce((x,y)=>x*y[1],folded?2:1);
 let optimum=Infinity, best;
 for(const seq of permutations(cells))for(let mask=0;mask<1<<c;mask++){
  let r=3*c*m;
  for(let i=0;i<c;i++){
   const j=(i+1)%c,[p,,t]=seq[i],[q,,u]=seq[j];
   if(t!==u)continue;
   const e=t&&j===0?-1:1,sign=(((mask>>i)^(mask>>j))&1)?-1:1;
   r+=e*sign*(m/(p*q))*(p-2)*(q-2);
  }
  if(r%4)throw Error("noninteger");
  cases++;
  if(r/4<optimum){optimum=r/4;best=[seq,mask];}
 }
 const [seq,mask]=best, expected=seq.map(x=>x[2]?2*x[1]:x[1]);
 if(folded)expected.push(2);expected.sort((a,b)=>a-b);
 for(const [A,B] of [[c,c+1],[c+1,c],[c+2,c+3]]){
  const coords=Array.from({length:c},(_,i)=>i===0?0:(B-c+1)+(i-1));
  const hi=(i,k)=>{const [p,q,t]=seq[i],w=k%q<q/p?1:0;return w^(mask>>i&1)^(t?k&1:0);};
  const height=(x)=>{const k=Math.floor(x/A),i=Math.min(x%A,c-1);return B*k+coords[i]+(i===0?B-c+1:1)*hi(i,k);};
  let r=0;
  for(let x=0;x<m*A;x++){const d=height(x+1)-height(x);if(d<0)throw Error("bad staircase");if(d>0)r++;}
  eq(r,optimum);words++;stations+=m*A;
  const orders=new Set();
  for(let i=0;i<c;i++)for(const d of spectrum(Array.from({length:m},(_,k)=>hi(i,k))))orders.add(d);
  eq([...orders].sort((a,b)=>a-b),expected);
 }
 if(c===2&&!folded&&cells.some(x=>x[0]===2))eq(optimum,3*m/2);
 return optimum;
}
const base=[[2,2],[3,3],[5,5],[7,7],[11,11]];
for(let mask=1;mask<32;mask++){
 const cells=base.filter((_,i)=>mask>>i&1);
 if(cells.length<2)continue;
 test(cells.map((x,i)=>[x[0],(i===0&&cells.length<4)?x[1]*x[1]:x[1],false]));
 if(cells.some(x=>x[0]===2))continue;
 for(let t=1;t<1<<cells.length;t++){
  test(cells.map((x,i)=>[x[0],x[1],Boolean(t>>i&1)]));
 }
}
console.log({cyclicSignsAndOrders:cases,constructedWords:words,checkedExpandedHorizontalSteps:stations});