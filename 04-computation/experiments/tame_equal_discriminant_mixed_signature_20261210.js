// Exact replay of the same-discriminant, mixed-signature degree-16 example.
const sites=[[5,2],[13,2],[73,5],[89,3],[113,3]];
const M=[4,4,4,2,2], cols=[[1,0,1,0,0],[0,1,1,0,0],[1,1,1,0,0],[1,0,1,1,0],[1,0,1,0,1]];
function pow(a,b,p){let z=1;while(b){if(b%2)z=z*a%p;a=a*a%p;b=Math.floor(b/2);}return z;}
function ex(p,g,q){
  const t=pow(g,(p-1)/4,p),z=pow(q,(p-1)/4,p);
  if(pow(t,2,p)!==p-1)throw Error("bad local generator");
  return [0,1,2,3].find(i=>pow(t,i,p)===z);
}
function comb(cs){return M.map((m,j)=>cs.reduce((s,x,i)=>s+x*cols[i][j],0)%m);}
function order(x,m){for(let k=1;k<=4;k++)if(x.every((y,j)=>k*y%m[j]===0))return k;}
const gen=new Set, es=sites.map(([p,g])=>ex(p,g,2)), sj=sites.map(([p])=>(p-1)/4%2);
for(let i=0;i<4**5;i++)gen.add(comb(cols.map((_,j)=>Math.floor(i/4**j)%4)).join());
for(let i=0;i<5;i++){
  const [p]=sites[i];
  if(p%4!==1||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(d=>p%d===0))throw Error("bad prime");
  if(order(cols[i].slice(0,2),M.slice(0,2))!==4||order(cols[i].slice(2),M.slice(2))!==4)throw Error("short inertia");
}
const frob=comb(es), conjugation=comb(sj.map(s=>2*s));
if(es.join()!=="1,1,0,0,0"||gen.size!==256||frob.join()!=="1,1,2,0,0"||conjugation.join()!=="2,2,0,0,0")throw Error("wrong arithmetic");
console.log(JSON.stringify({primes:sites.map(a=>a[0]),frob,conjugation,jointOrder:gen.size,ramifiedProduct:sites.reduce((v,[p])=>v*p,1)}));
