
function run(M,ps,m){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const old=Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1),n=old.length,P=ps.reduce((u,v)=>u*v,1);
 const ng=old.map((x,i)=>(old[(i+1)%n]+(i+1===n?M:0))-x),L=Math.max(...old.map((_,i)=>Array.from({length:m+ps.length},(_,j)=>ng[(i+j)%n]).reduce((u,v)=>u+v)));
 if(ps.some(p=>p<=L))throw Error('not far');
 const all=Array.from({length:M*P},(_,i)=>i).filter(i=>gcd(i,M)===1),take=[];
 for(let i=0;i<all.length;i++)if(ps.every(p=>all[i]%p))take.push(i);
 const weight=d=>{
  let z=0,b=1;
  for(let j=0;j<=d;j++){
   z+=(-1)**j*b*ps.reduce((u,p)=>u*(p-m-1-j),1);
   b=b*(d-j)/(j+1);
  }
  return z;
 };
 const actual=new Map(),expect=new Map(),masks=new Uint32Array(2**m);
 const add=(bank,key,n)=>bank.set(key,(bank.get(key)||0)+n);
 for(let i=0;i<take.length;i++){
  let ids=take.slice(i,i+m+1);while(ids.length<m+1)ids.push(take[ids.length+i-take.length]+all.length);
  const d=ids.slice(1).map((x,j)=>x-ids[j]-1);
  const steps=ids.slice(1).map((x,j)=>(all[x%all.length]+Math.floor(x/all.length)*M*P)-(all[ids[j]%all.length]+Math.floor(ids[j]/all.length)*M*P));
  add(actual,[all[ids[0]]%M,d,steps].join('|'),1);masks[d.reduce((mask,x,j)=>mask+(x===0?2**j:0),0)]++;
 }
 for(let i=0;i<n;i++){
  const d=[],steps=[];
  function dfs(j,b,idx){
   if(j===m){add(expect,[old[i],d,steps].join('|'),weight(ps.length-b));return;}
   let s=0;for(let x=0;x<=b;x++){d.push(x);s+=ng[(idx+x)%n];steps.push(s);dfs(j+1,b-x,idx+x+1);steps.pop();d.pop();}
  }
  dfs(0,ps.length,i);
 }
 for(const [key,val] of expect)if((actual.get(key)||0)!==val)throw Error(JSON.stringify({key,val,got:actual.get(key)}));
 for(const [key,val] of actual)if(expect.get(key)!==val)throw Error('extra '+key);
 for(let a=0;a<2**m;a++){
  let t=a.toString(2).replace(/0/g,'').length;
  const got=masks.reduce((u,v,i)=>u+((i&a)===a?v:0),0);
  if(got!==n*ps.reduce((u,p)=>u*(p-1-t),1))throw Error('occupancy');
 }
 return {M,ps,m,L,starts:take.length,keys:actual.size};
}
for(const args of [[6,[13],3],[15,[17,19],3],[30,[29,31],4],[30,[31,37,41],4],[30,[31,43],5]])console.log(JSON.stringify(run(...args)));