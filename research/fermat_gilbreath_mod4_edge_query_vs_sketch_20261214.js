const mod=(x,m)=>((x%m)+m)%m;
function lift(r, sig, m, s=1){
 if(r.length===1)return [r[0]||m];
 const y=lift(r.slice(1).map((z,i)=>mod(sig[s][i]*(z-r[i]),m)),sig,m,s+1);
 const p=[0];for(let i=0;i<y.length;i++)p.push(p[i]+sig[s][i]*y[i]);
 const lo=1-Math.min(...p), x=lo+mod(r[0]-lo,m);
 return p.map(z=>x+z);
}
function triangle(x){const a=[x];while(x.length>1){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));a.push(x)}return a}
function read(r,sig){
 const h=[r.map(x=>x&3)], g=[];
 for(let s=1;s<r.length;s++){
  h.push(h[s-1].slice(1).map((v,i)=>mod(v-h[s-1][i],4)));
  g[s]=h[s].map((v,i)=>(v&1)&&sig[s][i]<0?1:0);
 }
 return h.map((row,d)=>row.map((v,i)=>{
  let b=0;for(let s=1;s<=d;s++)for(let j=0;j<=d-s;j++)if((j&(d-s))===j)b^=g[s][i+j];
  return (v+2*b)&3
 }));
}
function signs(n, mask){let k=0;return Array.from({length:n},(_,s)=>s?Array.from({length:n-s},()=>((mask>>k++)&1)?-1:1):[]);}
let total=0, queryFlips=0, fixed=0;
for(let n=1;n<=4;n++)for(let w=0;w<4**n;w++){
 const r=Array.from({length:n},(_,i)=>(w>>(2*i))&3), signsCount=n*(n-1)/2, base=triangle(r);
 const odd=base.slice(1).flat().filter(x=>x&1).length;
 let first=r.findIndex(x=>(x&1)!==(r[0]&1));if(first<0)first=n;
 const board=new Set(), edge=new Set(), vals=[];
 for(let b=0;b<2**signsCount;b++){
  const sig=signs(n,b), x=lift(r,sig,4), t=triangle(x), out=read(r,sig);
  if(x.some((v,i)=>v<=0||v%4!==r[i]))throw Error('residue');
  if(t.some((row,s)=>row.some((v,i)=>v%4!==out[s][i]||(s&&sig[s][i]*(t[s-1][i+1]-t[s-1][i])!==v))))throw Error('chart');
  const e=t.map(row=>row[0]&3).join(''); vals.push(e);edge.add(e);board.add(out.flat().join(''));total++;
 }
 if(board.size!==2**odd||edge.size!==2**(n-first))throw Error('support');
 let k=0;
 for(let s=1;s<n;s++)for(let i=0;i<n-s;i++,k++)if(base[s][i]&1){
  if(vals[0]===vals[1<<k])throw Error('query');
  queryFlips++;
 }
 fixed+=first;
}
let seed=0x214fc6ab;
const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>8};
for(let z=0;z<2000;z++){
 const n=5+(rng()%9), M=4*[3,15,105][rng()%3], r=Array.from({length:n},()=>rng()%M);
 const sig=Array.from({length:n},(_,s)=>s?Array.from({length:n-s},()=>rng()&1?-1:1):[]);
 const x=lift(r,sig,M), t=triangle(x), out=read(r,sig);
 if(x.some((v,i)=>v%M!==r[i]||v<=0)||t.some((row,s)=>row.some((v,i)=>v%4!==out[s][i]||(s&&sig[s][i]*(t[s-1][i+1]-t[s-1][i])!==v))))throw Error('wide');
}
const a=[1,1,2], sr=Array.from({length:8},(_,b)=>lift(a,signs(3,b),4));
console.log(JSON.stringify({total,queryFlips,fixed,wide:2000,example:[sr.find(x=>triangle(x)[2][0]%4===1),sr.find(x=>triangle(x)[2][0]%4===3)]}));