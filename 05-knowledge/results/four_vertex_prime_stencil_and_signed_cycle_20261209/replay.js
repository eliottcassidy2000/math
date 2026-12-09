const ok=(c,m)=>{if(!c)throw Error(m);};
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+1+k])).flat();
function scores(n,mask){
 const es=pairs(n),E=Array.from({length:n},()=>Array(n).fill(0));
 function perm(path){
  if(path.length===n){E[path[0]][path[n-1]]++;return;}
  for(let i=0;i<n;i++)if(!path.includes(i)){
   const t=path.at(-1);
   if(path.length){const j=es.findIndex(([a,b])=>a===Math.min(t,i)&&b===Math.max(t,i)); if((t<i)===Boolean(mask>>j&1))continue;}
   perm([...path,i]);
  }
 }perm([]);return E;
}
const pop=x=>x?1+pop(x&(x-1)):0;
const es=pairs(4);
function tab(n,free,base=0){
 return Array.from({length:8},(_,w)=>scores(n,base^free.reduce((v,edge,i)=>v+((w>>i&1)<<(pairs(n).findIndex(e=>String(e)===String(edge)))),0)));
}
const free=[[0,1],[0,2],[2,3]],ep=tab(4,free),layers=[0,0,0,0],E=Array.from({length:4},()=>Array(4).fill(0));
for(let w=0;w<8;w++){
 let H=ep[w].flat().reduce((s,x)=>s+x,0);
 let [x,y,z]=[w&1,w>>1&1,w>>2&1];
 ok(H===1+2*y*(1-x+z),'triangle polynomial');
 layers[pop(w)]+=H;
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)E[i][j]+=(-1)**(3-pop(w))*ep[w][i][j];
}
ok(String(layers)==='1,5,7,3','signed layer');
ok(E[1][3]===1&&E[3][1]===-1&&E.flat().filter(Boolean).length===2,'endpoint cubic');
const candidates=[];
for(let m=0;m<64;m++)if(pop(m)===3){
 const free=es.filter((_,i)=>m>>i&1),t=tab(4,free),c=[0,0,0,0];
 t.forEach((e,w)=>c[pop(w)]+=e.flat().reduce((a,b)=>a+b,0));
 if(String(c)==='1,5,7,3')candidates.push(free);
}
ok(candidates.length===2,'classification');
const pos=pairs(5).findIndex(([a,b])=>a===1&&b===4);
const T=tab(5,free,1<<pos); // outsider beats 1, while 3 beats outsider.
const total=T.reduce((s,e,w)=>s+(-1)**(3-pop(w))*e.flat().reduce((a,b)=>a+b,0),0);
ok(total===2,'added vertex does not expose the missing cubic');
for(const [u,v] of [[-7,5],[5,-1],[-1,-7]])ok(u*u-29===4*v,'rational cycle');
console.log({layers,E,candidates,total});
