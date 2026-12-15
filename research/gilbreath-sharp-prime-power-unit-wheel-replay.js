const mod=(x,p)=>(x%p+p)%p;
function census(p,k,a){
 const P=p**a;let raw=0,sat=0;
 for(let A=0;A<P;A++)for(let B=0;B<P;B++){
  if(mod(p**k*(A-B),P))continue;
  let f=0,h=0,y=0;const cut=new Set([0]);
  const add=(n,v)=>{for(let j=0;j<n;j++){f=mod(f+v,p);h=mod(h+f,p);y=mod(y+2*h,p);cut.add(mod(-y,p));}};
  for(let i=k-1;i>=1;i--){add(p,p**(k-1-i)*A);add(1,-(p**(k-i))*A);}
  add(p,p**(k-1)*A);add(1,0);add(p,-(p**(k-1))*B);
  for(let i=1;i<k;i++){add(1,p**(k-i)*B);add(p,-(p**(k-1-i))*B);}
  if(f!==0)throw Error('closure');
  const w=(p-cut.size)*p**(a-1);raw+=w;if(A===B)sat+=w;
 }
 const chi=Array.from({length:p},(_,i)=>i).some(i=>mod(i*i+3,p)===0)?1:-1,M=p===3?null:(p-chi)/3;
 const lowRaw=p===3?8:(p-1)*(M+1)**2, lowSat=p===3?4:(p-1)*(M+1);
 const wr=a<=k?p**(3*(a-1))*lowRaw:p**(2*(a-1)+k)*lowSat;
 if(raw!==wr||sat!==p**(2*(a-1))*lowSat)throw Error([p,k,a,raw,sat,wr]);
 return [p,k,a,raw,sat];
}
const result=[];
for(const p of [3,5,7,11,13])for(let k=1;k<=5;k++)for(let a=1;a<=(p===3?3:2);a++)result.push(census(p,k,a));
console.log(result.filter(([p,k])=>p<=5&&k<=2));