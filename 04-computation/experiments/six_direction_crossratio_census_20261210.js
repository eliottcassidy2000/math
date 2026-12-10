// Replay: node five_direction_rank_20261210.js
const cases=[[2,[1,1,0]],[2,[1,1,0,0]],[2,[1,0,1,0,0]],[2,[1,1,0,0,0,0]],[3,[1,0]],[3,[1,2,0]],[5,[2,0]]];
const out=[];
for(const [p,P] of cases){
  const m=P.length, q=p**m, digits=Array.from({length:q},(_,a)=>P.map((_,i)=>Math.floor(a/p**i)%p));
  const enc=a=>a.reduce((n,x,i)=>n+x*p**i,0);
  const add=(a,b)=>enc(digits[a].map((x,i)=>(x+digits[b][i])%p));
  function mul(a,b){
    const c=Array(2*m-1).fill(0);
    for(let i=0;i<m;i++)for(let j=0;j<m;j++)c[i+j]=(c[i+j]+digits[a][i]*digits[b][j])%p;
    for(let i=2*m-2;i>=m;i--)for(let j=0;j<m;j++)c[i-m+j]=(c[i-m+j]+p*p-c[i]*P[j])%p;
    return enc(c.slice(0,m));
  }
  let table=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>mul(a,b)));
  for(let a=1;a<q;a++)if(new Set(table[a]).size!==q)throw Error('not a field');
  function pow(a,n){let z=1;while(n){if(n%2)z=table[z][a];a=table[a][a];n=Math.floor(n/2)}return z;}
  function rank(t,u,v,balanced){
    let rows=Array.from({length:6*q},()=>new Uint8Array(q*q));
    for(let x=0;x<q;x++)for(let y=0;y<q;y++){
      const idx=x*q+y, ls=[x,y,add(x,y),add(x,table[t][y]),add(x,table[u][y]),add(x,table[v][y])];
      ls.forEach((z,i)=>rows[i*q+z][idx]=1);
    }
    if(balanced)rows=rows.filter((row,i)=>{
      if(i%q===0)return false;
      for(let j=0;j<q*q;j++)row[j]=(row[j]+p-rows[i-i%q][j])%p;
      return true;
    });
    if(p===2){
      let basis=new Map;
      for(let row of rows){
        let v=0n;for(let j=0;j<q*q;j++)if(row[j])v|=1n<<BigInt(j);
        while(v){const h=v&-v;if(!basis.has(h)){basis.set(h,v);break;}v^=basis.get(h);}
      }
      return basis.size;
    }
    let basis=[];
    for(let row of rows)for(let j=0;j<q*q;j++)if(row[j]){
      if(!basis[j]){
        let inv=1;while(inv*row[j]%p!==1)inv++;
        for(let l=j;l<q*q;l++)row[l]=row[l]*inv%p;
        basis[j]=row;break;
      }
      let a=row[j];for(let l=j;l<q*q;l++)row[l]=(row[l]+p*p-a*basis[j][l])%p;
    }
    return basis.filter(Boolean).length;
  }

const b2=n=>n*(n-1)/2;
function degreeRank(k,t,u,v){
 const piv=[];
 for(let j=1;j<k;j++){
   if(!digits[j].every((x,i)=>x<=digits[k][i]))continue;
   let col=[1,pow(t,j),pow(u,j),pow(v,j)];
   for(let i=0;i<4;i++)if(col[i]){
      if(!piv[i]){piv[i]=col;break}
      let z=table[col[i]][pow(piv[i][i],q-2)];
      for(let l=i;l<4;l++)col[l]=add(col[l],table[p-1][table[z][piv[i][l]]]);
   }
   if(piv.filter(Boolean).length===4)return 6;
 }
 return 2+piv.filter(Boolean).length;
}
let fset={},hit=false;
for(let t=2;t<q&&!hit;t++)for(let u=t+1;u<q&&!hit;u++)for(let v=u+1;v<q&&!hit;v++){
  let f=1;while([t,u,v].some(z=>pow(z,p**f)!==z))f++;
  const ranks=Array.from({length:q},(_,k)=>k?degreeRank(k,t,u,v):1);
  const total=ranks.reduce((a,b)=>a+b,0);
  if(fset[f]&&fset[f].total!==total){
    const [a,b,c]=fset[f].tuv, R=rank(a,b,c,false), S=rank(t,u,v,false);
    out.push({p,q,f,first:{...fset[f],rCheck:R},second:{tuv:[t,u,v],total,rCheck:S},diff:ranks.map((z,k)=>[k,z,fset[f].ranks[k]]).filter(x=>x[1]!==x[2])});
    hit=true;
  }
  if(!fset[f])fset[f]={tuv:[t,u,v],total,ranks};
}
if(!hit)out.push({p,q,summary:Object.fromEntries(Object.entries(fset).map(([f,o])=>[f,o.total]))});
}
const expected=[
  [8,{3:25}],[16,{4:63}],[32,{5:147}],[64,[325,323]],
  [9,{2:33}],[27,[130,127]],[25,[121,123]],
];
const seen=out.map(({q,summary,first,second})=>{
  if(summary)return [q,summary];
  if(first.total!==first.rCheck||second.total!==second.rCheck)throw Error('direct check mismatch');
  return [q,[first.total,second.total]];
});
if(JSON.stringify(seen)!==JSON.stringify(expected))throw Error('census differs from expected');
console.log(JSON.stringify(out));