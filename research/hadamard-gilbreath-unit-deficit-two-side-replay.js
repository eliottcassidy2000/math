function once(N,M){
 const W=new Int8Array(N), sideTables=[0,1].map(()=>Array.from({length:N+1},()=>new Int32Array(N))), res={val:-1};
 function max(s,t,cut){
  const rows=sideTables[s];let best=-1,save;
  function go(k,len){
   if(k===N){const h=len?rows[k][len-1]:M-(t===N),v=Math.min(h,M-h);if(v>best){best=v;save=rows[k].slice(0,len)}return best>=cut;}
   const grow=+(W[k]!==s), old=rows[k],dst=rows[k+1],L=+(t===k);
   if(grow)dst[0]=L;
   return read(0,grow?L:M-(k<t));
   function read(j,a){
    if(j===len)return go(k+1,len+grow);
    const b=old[j],x=a+b,y=a-b;
    if(x<=M){dst[j+grow]=x;if(read(j+1,x))return true;}
    if(b&&y>=0){dst[j+grow]=y;if(read(j+1,y))return true;}
    return false;
   }
  }
  go(0,0);return [best,save];
 }
 for(let w=0;w<(1<<(N-1));w++){
  let r=0;for(let k=1;k<N;k++)r+=(W[k]=(w>>(k-1))&1);
  const s=(2*r<=N?0:1);
  for(let i=0;i<=N;i++){
   const [a,u]=max(s,i,Infinity);if(a<=res.val)continue;
   const [b,v]=max(1-s,i,a);const h=Math.min(a,b);if(h<=res.val)continue;
   const base=[...(s===0?u:v)].reverse().concat(M-(i===N),[...(s===0?v:u)]);
   let row=base;while(row.length>1)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
   if(row[0]!==M-1||Math.min(base[0],M-base[0],base[N],M-base[N])!==h)throw Error("replay");
   Object.assign(res,{val:h,base,word:[...W].join(""),spill:i});
  }
 }
 return res;
}
// A large uniform cap is safe at each tested depth (see accompanying proof).
const byDepth = {13:8,14:12,15:20,16:35,17:46};
const n=Number(process.argv[2]||17);
const M=Number(process.argv[3]||300000);
const result=once(n,M);
if (M>=25741 && n in byDepth && result.val!==byDepth[n]) throw Error("maximum");
console.log(JSON.stringify({n,M,...result}));
