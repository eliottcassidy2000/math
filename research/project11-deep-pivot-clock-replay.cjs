function run(p,k){
 const q=p**k,m=x=>((x%q)+q)%q;
 const D=[...Array.from({length:q},(_,i)=>[1,i]),...Array.from({length:q/p},(_,i)=>[i*p,1])];
 const groups=Array.from({length:p+1},()=>[]);
 for(const v of D)groups[v[0]===1?v[1]%p:p].push(v);
 const order=Array.from({length:q/p},(_,k)=>groups.map(g=>g[k])).flat();
 const val=(x,h)=>{let t=0;while(t<h&&x%p===0){x/=p;t++;}return t};
 const pow=t=>p**t;
 function model(n){
  for(let j=1;j<=order.length;j++){
   if(n<=(2*j-1)*k)return [j-1,(j-1)*k,n-2*(j-1)*k];
   if(n<=2*j*k&&j<order.length)return [j-1,n-j*k,2*j*k-n];
  }
  return [order.length-1,(order.length-1)*k,k];
 }
 const found=Array(k+1).fill(0);
 for(let n=1;n<=(2*order.length-1)*k;n++){
  const [j,b,h]=model(n),[u,v]=order[j];
  const A=order.map(([a,b],i)=>[a,b,Math.max(0,Math.min(n,(2*i+1)*k)-i*k)]);
  const gen1=[-v*pow(b),u*pow(b)];
  const gen2=u===1?[pow(b+h),0]:[0,pow(b+h)];
  for(const [x,y] of [gen1,gen2])if(A.some(([a,b,e])=>val(a*x+b*y,e)<e))throw Error('bad generator');
  // The two tight rows give the predicted determinant of the kernel.
  const top=A.slice().sort((a,b)=>b[2]-a[2]);
  if(top[0][2]!==b+h || (top[1][2]??0)!==b)throw Error('wrong exponents');
  if(b>0&&((top[0][0]*top[1][1]-top[0][1]*top[1][0])%p===0))throw Error('not independent');
  for(const [a,c] of D){
   const f1=val(a*gen1[0]+c*gen1[1],n),f2=val(a*gen2[0]+c*gen2[1],n);
   const save=b+val(a*v-c*u,h);
   if(Math.min(f1,f2)!==save)throw Error('wrong saving');
  }
 }
 for(let e=0;e<=k;e++){
  const z=new Set(D.map(([a,b])=>a===1?'A'+(b%(p**e)):'B'+(a%(p**e))));
  found[e]=e===0?1:z.size;
 }
 return {p,k,stages:order.length,neededForModulus:found,precision:(2*order.length-1)*k};
}
const results=[run(2,1),run(2,2),run(2,3),run(3,2)];
if(results[1].stages!==6||results[1].precision!==22||results[2].stages!==12)throw Error('scale');
console.log(results);