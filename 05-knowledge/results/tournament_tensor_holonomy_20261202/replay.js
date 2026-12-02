const check=(b)=>{if(!b)throw Error("replay");};
function scan(r,q,S){
 const M=new Set(S), visited=new Set(), local=Array.from({length:r},()=>new Set());
 let reverse=0,low=0,c=0;
 function test(x){
   let p=x.map((v,j)=>j===r-1?M.has((v-x[0])/(r-1)):M.has(x[j+1]-v));
   if(r===3){if(p.every(y=>!y))reverse++;if(p.some(Boolean))low++;}
   if(!p.every(Boolean))return;
   const d=x[1]-x[0];check(x.every((v,j)=>v===x[0]+j*d));c++;
   let k=x.join(",");check(!visited.has(k));visited.add(k);
   x.forEach((v,j)=>{let a=v+","+x[(j+1)%r];check(!local[j].has(a));local[j].add(a);});
 }
 function build(x){if(x.length===r){test(x);return;}for(let j=1;j<=q;j++)build([...x,j]);}
 build([]);check(c===S.reduce((a,d)=>a+Math.max(0,q-(r-1)*d),0));
 if(r===3)check(reverse===q**3-low);
 console.log({r,q,S,c,reverse});
}
scan(3,12,[1,2,4]);scan(4,22,[1,2,5,6]);scan(5,25,[1,2,6]);
function holonomy(q,f){
  const a=Array.from({length:3*q},()=>Array(3*q).fill(0));
  const perm=Array.from({length:q},(_,i)=>i<f?i:f+(i+1-f)%(q-f));
  function set(x,y,b){a[x][y]=b;a[y][x]=1-b;}
  for(let j=0;j<3;j++)for(let u=0;u<q;u++)for(let v=u+1;v<q;v++)set(j*q+u,j*q+v,1);
  for(let j=0;j<3;j++)for(let u=0;u<q;u++)for(let v=0;v<q;v++)set(j*q+u,((j+1)%3)*q+v,(j===2?perm[u]:u)===v?1:0);
  let plus=0,minus=0,cyc=0;
  for(let u=0;u<q;u++)for(let v=q;v<2*q;v++)for(let w=2*q;w<3*q;w++){
    const z=a[u][v]+a[v][w]+a[w][u];plus+=z===3;minus+=z===0;
  }
  for(let u=0;u<3*q;u++)for(let v=u+1;v<3*q;v++)for(let w=v+1;w<3*q;w++){
    const z=a[u][v]+a[v][w]+a[w][u];cyc+=z===3||z===0;
  }
  check(plus===f&&plus+minus===q**3-3*q*q+3*q);check(a.every((r,i)=>r.reduce((x,y)=>x+y)===2*q-1-i%q));
  return cyc;
}
for(let q=2;q<=11;q++){let base=holonomy(q,q);for(let f=0;f<=q-2;f++)check(holonomy(q,f)===base);}
console.log("holonomy and ordinary cycle count verified for panel sizes 2 through 11");