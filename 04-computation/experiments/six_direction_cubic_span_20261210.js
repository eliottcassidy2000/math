// Replay: node five_direction_rank_20261210.js
const cases=[[2,[1,1,0]],[2,[1,1,0,0,0,0]]];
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

  const Q=2**(m/3), K=Array.from({length:q},(_,i)=>i).filter(i=>pow(i,Q)===i);
  let inv=Array.from({length:q},(_,i)=>pow(i,q-2));
  function rank(mat){
    const piv=[];
    for(let row of mat)for(let j=0;j<row.length;j++)if(row[j]){
      if(!piv[j]){piv[j]=row;break;}
      const c=table[row[j]][inv[piv[j][j]]];
      for(let l=j;l<row.length;l++)row[l]^=table[c][piv[j][l]];
    }
    return piv.filter(Boolean).length;
  }
  const moore=x=>[x,pow(x,Q),pow(x,Q*Q)];
  const fw=Array.from({length:q},(_,x)=>moore(x));
  const gp=Array.from({length:q},(_,x)=>moore(pow(x,Q+1)));
  const stats={};
  for(let t=2;t<q;t++)for(let u=t+1;u<q;u++)for(let v=u+1;v<q;v++){
    const S=[1,t,u,v], span=rank(S.map(x=>[...fw[x]])), rowRank=rank(S.map(x=>[...fw[x],...gp[x]]));
    const k=span+":"+rowRank;stats[k]=(stats[k]||0)+1;
  }
  const b2=n=>n*(n-1)/2,b3=n=>n*(n-1)*(n-2)/6;
  const expected=[b3(Q-2),(Q+1)*(b2(Q-2)*(Q*Q-Q)+2*Q*b3(Q-1)),(Q-2)*(Q*Q-2*Q+2)*Q*(Q*Q-1)/6];
  const got=["1:2","2:3","3:3"].map(k=>stats[k]||0);
  if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify({got,expected}));
  const witnesses=q===64?[[1,2,3,4],[1,2,5,10]].map(S=>{
    const L=[];
    for(let a of K)for(let b of K)for(let c of K)for(let d of K){
      const ell=[a,b,c,d];
      if(!ell.some(Boolean)||ell.find(Boolean)!==1)continue;
      const moment=j=>ell.reduce((s,w,k)=>s^table[w][pow(S[k],j)],0);
      if(!moment(1))L.push([ell,moment(Q+1)]);
    }
    return {S,L};
  }):[];
  out.push({q,stats,expected,witnesses});
}
console.log(JSON.stringify(out));
