function audit(N,onlyActual=true) {
const composite = new Uint8Array(N>>1);
for(let p=3;p*p<N;p+=2)if(!composite[p>>1])
  for(let k=p*p;k<N;k+=2*p)composite[k>>1]=1;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function screen(z,i,t){
  let g=0,r=0,lo=z[i],hi=lo;
  for(let j=0;j<=t;j++){
    const h=z[i+j];g=gcd(g,Math.abs(h-z[i]));lo=Math.min(lo,h);hi=Math.max(hi,h);
    if((j&t)===j)r^=h;
  }
  const v=[];if(!g)return [0];
  for(let h=(r&(g&-g))?g:0;h<=hi-lo;h+=2*g)v.push(h);
  return v;
}
const hist={},first={},screenHist={},firstScreen={};
let p=[],z=[],count=0,max=0;
for(let n=3;n<N;n+=2) if(!composite[n>>1]){
  const prev=p.at(-1);p.push(n);if(prev!==undefined)z.push((n-prev)/2);
  if(p.length>7){p.shift();z.shift();}
  if(p.length<7||z[0]!==z[2]||z[3]!==z[5])continue;
  const s=Math.abs(z[0]-z[3]),x=Math.abs(Math.abs(z[1]-z[0])-s),y=Math.abs(Math.abs(z[4]-z[3])-s);
  if(onlyActual&&x!==y)continue;
  const F=screen(z,0,5);if(!F.includes(0)||!screen(z,1,3).includes(0))continue;
  const X=screen(z,1,2).filter(a=>[[2,2],[0,3],[2,3],[0,4],[1,4]].every(([i,t])=>screen(z,i,t).includes(a)));
  if(!X.length)continue;
  for(const a of X)for(const b of X)if(!F.includes(Math.abs(a-b)))throw Error([p,X,F]);
  const k=X.length;const e={p:p.slice(),z:z.slice(),X,F,actual:[x,y]};
  screenHist[k]=(screenHist[k]||0)+1;firstScreen[k]??=e;
  if(x===y){if(!X.includes(x))throw Error('true matching height absent');hist[k]=(hist[k]||0)+1;first[k]??=e;max=Math.max(max,k);}
  count++;
}
return {N,onlyActual,count,hist,max,first,screenHist,firstScreen};
}

const results=audit(Number(process.argv[2]||100000000),process.argv[3]!=="all");
if(results.N===100000000&&results.onlyActual &&
 (results.count!==2622||results.max!==13||results.first[9].p[0]!==7007191||results.first[13].p[0]!==91257889))
 throw Error(JSON.stringify(results));
console.log(JSON.stringify(results,null,2));
