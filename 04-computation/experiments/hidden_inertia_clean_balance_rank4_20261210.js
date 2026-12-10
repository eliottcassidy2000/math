// Fixed-rank, clean order-four board; bit 0 corresponds to the first coordinate.
const lift=x=>[0,1,2,3].map(i=>x>>i&1);
const cols=Array.from({length:8},(_,x)=>lift(1+2*x));
cols[3][3]=2;
cols[7]=[0,1,2,3].map(j=>(16-cols.slice(0,7).reduce((s,v)=>s+v[j],0))%4);
function independent3(S){
  for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)
    if(S.includes(S[i]^S[j]))return false;
  return true;
}
const count=Array(16).fill(0);
for(let mask=1;mask<1<<15;mask++){
  const S=Array.from({length:15},(_,j)=>j+1).filter((_,j)=>mask>>j&1);
  if(S.reduce((s,x)=>s^x,0)===0&&independent3(S))count[S.length]++;
}
const mod2=cols.map(v=>v.reduce((s,x,j)=>s+((x%2)<<j),0));
if(new Set(mod2).size!==8||!independent3(mod2))throw Error("independence");
if(cols[0].some((_,j)=>cols.reduce((s,v)=>s+v[j],0)%4))throw Error("balance");
function span(C){
  let vals=new Set([0]);
  for(const v of C){
    const out=new Set;
    for(let x of vals)for(let k=0;k<4;k++){
      let z=0;for(let j=0;j<4;j++)z+=((Math.floor(x/4**j)+k*v[j])%4)*4**j;
      out.add(z);
    }
    vals=out;
  }
  return vals.size;
}
if(span(cols)!==256||span(cols.slice(0,4))!==128||count[6]!==0||count[7]!==0)throw Error("wrong size");
console.log(JSON.stringify({balancedThreeIndependentCensus:count,cols}));
