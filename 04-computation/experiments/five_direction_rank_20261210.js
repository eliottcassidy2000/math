// Replay: node five_direction_rank_20261210.js
const cases=[
  [2,[1,1]],[2,[1,1,0]],[2,[1,1,0,0]],[2,[1,0,1,0,0]],[2,[1,1,0,0,0,0]],
  [3,[1,0]],[3,[1,2,0]],[5,[0]],[5,[2,0]],[7,[1,0]],
];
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
  function rank(t,u,balanced){
    let rows=Array.from({length:5*q},()=>new Uint8Array(q*q));
    for(let x=0;x<q;x++)for(let y=0;y<q;y++){
      const idx=x*q+y, ls=[x,y,add(x,y),add(x,table[t][y]),add(x,table[u][y])];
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
  let census={},tested=new Set;
  for(let t=2;t<q;t++)for(let u=t+1;u<q;u++){
    let f=1;while(pow(t,p**f)!==t||pow(u,p**f)!==u)f++;
    const d=m/f, b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
    const loss=3*m+b2(m)+f*(b2(d)+b3(d))+(p>2?m*(d+1):0)+(p>3?m:0);
    const expected=5*q-4-loss;
    census[f]=(census[f]||0)+1;
    if(q>16&&tested.has(f))continue;
    tested.add(f);
    const full=rank(t,u,false), bal=rank(t,u,true);
    if(full!==expected||bal!==full-Math.min(5,q))throw Error(JSON.stringify({p,m,t,u,f,full,bal,expected}));
  }
  out.push({q,census});
}
console.log(JSON.stringify(out));
