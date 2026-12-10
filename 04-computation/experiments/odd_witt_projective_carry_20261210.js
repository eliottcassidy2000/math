// Replay: node odd_witt_projective_carry_20261210.js
const cases=[[3,[1,0]],[3,[1,2,0]],[3,[1,2,0,0,0]]];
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

  const exceptional=[];
  for(let t=p;t<q;t++){
    const z=add(t,table[t][t]), t3=pow(t,3);
    let isGen=false;
    for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(z===add(a,table[b][t3]))isGen=true;
    if(isGen)exceptional.push(t);
  }
  const expected=Number(m%2===0)*6+Number(m%3===0)*6;
  if(exceptional.length!==expected)throw Error("exceptional ratio count");
  out.push({q,exceptional});
}
console.log(JSON.stringify(out));
