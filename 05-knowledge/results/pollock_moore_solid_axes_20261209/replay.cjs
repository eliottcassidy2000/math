'use strict';
const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
const mod=(x,p)=>((x%p)+p)%p;
const T=n=>n*(n+1)/2, F=n=>(n**3-n)/6, O=n=>(2*n**3+n)/3;
const C=n=>n*n*(n*n+2)/3, Q=r=>(2*r*r+2*r+1)**2;
const sum=a=>a.reduce((x,y)=>x+y,0);
for(let h=-10000;h<=10000;h++){
  if(!h)continue;
  const q=Math.ceil(Math.sqrt(Math.abs(h))), y=mod(-Math.abs(h)-1,q);
  const x=(Math.abs(h)+(q+1)*(y+1))/q;
  eq(T(x+q)+T(y)-T(x)-T(y+q+1),Math.abs(h));
}
{
 const p=5003,m=(p-1)/2, N=115207132561;
 const ports=[1692,877,3250,2339], offsets=[[1,127,2217],[5,1460,1754],[0,426,1669],[0,3,2098]];
 for(let i=0;i<4;i++){
   const xs=[ports[i],...offsets[i].flatMap(j=>[m-j,m+1+j])];
   if(xs.some(j=>j<1))throw Error('nonpositive octahedral index');
   eq(sum(xs.map(O)),N+i);
 }
}
{
 const p=10009,m=(p-1)/2;
 for(const [u,a,N] of [[29,[48,10],83570860199],[271,[29,30],83570860200]]){
   const xs=[u,...a.flatMap(j=>[m-j,m+1+j])];
   if(xs.some(j=>j<2))throw Error('nonpositive tetrahedral index');
   eq(sum(xs.map(F)),N);
 }
}
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43]){
  let image=new Set(),regular=new Set();
  for(let r=0;r<p;r++){
    const w=2*r*r+2*r+1, z=(w*w)%p;
    image.add(z);
    if((4*(2*r+1)*w)%p!==0)regular.add(z);
  }
  for(let k=0;k<2;k++)regular=new Set([...regular].flatMap(a=>[...image].map(b=>(a+b)%p)));
  eq(regular.size,p);
}
function count24(r){
  const h=Math.floor(r/2);
  let count=(2*h+1)**4+(2*Math.floor((r+1)/2))**4;
  for(let a=h+1;a<=r;a++)count+=8*(2*(r-a)+1)**3;
  for(let a=.5;a<r;a++)if(a>r/2)count+=8*(2*Math.floor(r-a+.5))**3;
  return count;
}
for(let r=0;r<15;r++)eq(count24(r),Q(r));
function budget(f,H) {
  const a=[];for(let i=1;f(i)<=H;i++)a.push(f(i));
  const dp=new Uint8Array(H+1);
  let max=0,last=0;
  for(let n=1;n<=H;n++){
    let best=255;
    for(const x of a){if(x>n)break;best=Math.min(best,1+dp[n-x]);if(best===1)break;}
    dp[n]=best;
    if(best>=max){max=best;last=n;}
  }
  return {dp,max,last};
}
const b=budget(C,2000000);
eq([b.max,b.last,b.dp[352]],[11,33120,11]);
let i=1;while(C(i)-C(i-1)<=2000000-33121+1)i++;
eq([i-1,2000000+C(i-1)],[114,58307336]);
const q=budget(n=>Q(n-1),500000);
eq([q.max,q.dp[2793],q.dp[3249],q.last],[33,33,33,3249]);
console.log('Pollock witnesses, 24-cell regular lifts, and certified quartic prefixes passed.');
