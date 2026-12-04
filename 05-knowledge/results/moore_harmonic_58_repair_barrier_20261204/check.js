
const mod=(a,q)=>(a%q+q)%q;
function harmonic(q){
 const inv=Array(q).fill(0);for(let x=1;x<q;++x)for(let y=1;y<q;++y)if(x*y%q===1)inv[x]=y;
 const pairs=[], ids=Array.from({length:q+1},()=>Array(q+1).fill(-1));
 for(let x=1;x<q;x++)for(let y=x+1;y<q;y++){ids[x][y]=ids[y][x]=pairs.length;pairs.push([x,y]);}
 const adj=pairs.map(([x,y])=>{const a=[];for(let i=1;i<q;i++){
  if(i===x||i===y)continue;
  const den=mod(2*i-x-y,q),j=mod(((x+y)*i-2*x*y)*inv[den],q);
  if(i<j&&ids[i][j]>=0)a.push(ids[i][j]);
 }return a;});
 return {pairs,ids,adj};
}
function scan(){
 const q=59,{pairs,ids,adj}=harmonic(q), n=pairs.length;
 const m=pairs.map(()=>new Int8Array(q).fill(-1)), mat=pairs.map(()=>new Uint8Array(n));
 let edges=0;for(let e=0;e<n;e++)for(const f of adj[e]){const [x,y]=pairs[f];if(m[e][x]!==-1||m[e][y]!==-1)throw Error('matching');m[e][x]=m[e][y]=1; mat[e][f]=1;edges++;}
 const wedge=(a)=>{for(let e=0;e<a.length;e++){const seen=new Set();for(const f of a[e])for(const g of a[f])if(g!==e){if(seen.has(g)||a[e].includes(g))throw Error('girth');seen.add(g)}}};
 wedge(adj); const u=pairs.flatMap(([a,b],e)=>a+b===59?[e]:[]);
 const full=adj.map(([...row],e)=>[...row,n+pairs[e][0]-1,n+pairs[e][1]-1,...(u.includes(e)?[n+58]:[])]);for(let x=1;x<q;x++)full.push(pairs.flatMap(([a,b],e)=>a===x||b===x?[e]:[]));full.push(u);wedge(full);
 const seen=new Set(), bins=Array.from({length:5},()=>({count:0,orbits:0,min:100})), examples=[];
 let best=100,minWithU=100,numWithU=0;
 for(let e=0;e<n;e++){const [a,b]=pairs[e];for(let f=e+1;f<n;f++){
  if(mat[e][f]||seen.has(e*n+f))continue;
  const [c,d]=pairs[f];if(a===c||a===d||b===c||b===d)continue;
  for(let s=1;s<q;s++){const i=ids[a*s%q][b*s%q],j=ids[c*s%q][d*s%q];seen.add(Math.min(i,j)*n+Math.max(i,j));}
  const me=adj[e].filter(i=>pairs[i].includes(c)||pairs[i].includes(d));
  const mf=adj[f].filter(i=>pairs[i].includes(a)||pairs[i].includes(b));
  const k=me.length+mf.length, flags=[m[e][c],m[e][d],m[f][a],m[f][b]].filter(i=>i===1).length;if(k!==flags)throw Error('count');
  let cost=k;const x=adj[e].filter(i=>!me.includes(i)),y=adj[f].filter(i=>!mf.includes(i));
  for(const i of x)for(const j of y)if(i===j||mat[i][j])cost++;
  bins[k].orbits++;bins[k].min=Math.min(bins[k].min,cost);
  // Orbit size under scaling equals 58 / stabilizer.
  let stab=0;for(let s=1;s<q;s++){const i=ids[a*s%q][b*s%q],j=ids[c*s%q][d*s%q];if((i===e&&j===f)||(i===f&&j===e))stab++;}
  const count=58/stab;bins[k].count+=count;
  let costU=cost;
  if(u.includes(e)&&u.includes(f))costU=Infinity;
  else if(u.includes(e))costU+=y.filter(i=>u.includes(i)).length;
  else if(u.includes(f))costU+=x.filter(i=>u.includes(i)).length;
  if(cost<best){best=cost;examples.length=0;}if(cost===best)examples.push({e:[a,b],f:[c,d],count});
  if(costU<minWithU){minWithU=costU;numWithU=0;}if(costU===minWithU)numWithU+=count;
 }}

 const fullEdges=full.reduce((t,row)=>t+row.length,0)/2;
 const witness=[[[1,2],[39,55]],[[1,2],[22,49]],[[39,49],[1,5]],[[39,49],[2,42]],[[6,54],[14,53]],[[7,23],[4,36]],[[17,51],[32,37]],[[18,48],[23,40]],[[25,58],[11,20]],[[29,53],[12,34]]];
 for(const [x,y] of witness){const i=ids[x[0]][x[1]],j=ids[y[0]][y[1]];if(!full[i].includes(j)||!full[j].includes(i))throw Error('old edge');full[i]=full[i].filter(g=>g!==j);full[j]=full[j].filter(g=>g!==i);}
 const i=ids[1][2],j=ids[39][49];full[i].push(j);full[j].push(i);wedge(full);
 return {edges:edges/2, fullEdges, u:u.length, bins,best,minWithU,numWithU,examples};
}

function checkHoSi(){
 const B=[0,2,7,19,21,24,28,44],P=[0,1,2,3,5,4,6,7],e=[];
 function h(u,v){if(u>v)return h(v,u);const x=Math.floor(u/5),y=Math.floor(v/5), i=u%5,j=v%5;
 if(y===x)return mod(j-i,5)===(x<5?1:2)||mod(i-j,5)===(x<5?1:2);
 return x<5&&y>=5&&mod(x*(y-5)+i,5)===j;}
 function t(x,y,z){if(y===7)return mod(2*x-z,7);if(z===7)return mod((x+y)*4,7);
 const d=mod(2*z-x-y,7);if(!d)return 7;
 let i=1;while(d*i%7!==1)i++;return mod(((x+y)*z-2*x*y)*i,7);}
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){const w=Array.from({length:50},(_,k)=>k).filter(k=>h(B[i],k)&&h(B[j],k));if(w.length!==1)throw Error('duad');e.push([i,j,w[0]]);}
 let n=0;
 for(const [i,j,u] of e)for(const [k,l,v] of e)if(u<v){
 const [x,y]=[P[i],P[j]].sort((a,b)=>a-b);
 const pred=i!==k&&i!==l&&j!==k&&j!==l&&t(x,y,P[k])===P[l];
 if(h(u,v)!==pred)throw Error('HoSi correspondence');n+=Number(pred);
 }if(n!==42)throw Error('HoSi count');
}
checkHoSi();
const r=scan();if(r.edges!==22330||r.fullEdges!==25665||r.u!==29||r.bins[0].count!==29||r.bins[1].count!==0||r.best!==10||r.minWithU!==10||r.numWithU!==464)throw Error('census');
console.log(JSON.stringify(r,null,2));
