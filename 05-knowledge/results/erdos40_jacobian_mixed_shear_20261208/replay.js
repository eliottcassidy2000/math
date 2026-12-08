function test(p){
 const s=i=>2*p*i+(i*i)%p,M=8*p*p,L=2*p,N=16*L*L*p**4,H=Math.floor(Math.sqrt(N));
 const a=[],b=[],c=[];
 for(let y=0;y<p;y++)for(let x=0;x<p;x++){
  const tag=s(x)+M*s(y);
  b.push(1+L*tag);
  a.push(1+L*tag+((x+y)*(x+y))%p);
  c.push(1+L*tag+(x*x)%p);
  const X=(x+(x+y)*(x+y))%p,Y=(x+y)%p;
  const yy=(Y-X+Y*Y)%p,xx=(X-Y*Y)%p;
  const mod=t=>(t%p+p)%p;
  if(mod(xx)!==x||mod(yy)!==y)throw Error('inverse failure');
 }
 function counts(v){
  const sums=new Map(),gaps=new Map();for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){
   const n=v[i]+v[j]; sums.set(n,(sums.get(n)??0)+1);
   if(i!==j&&v[j]-v[i]<=H){let d=v[j]-v[i];gaps.set(d,(gaps.get(d)??0)+1);}
  }
  return [Math.max(...sums.values()),Math.max(...gaps.values())];
 }
 const t=[counts(b),counts(c),counts(a)];
 if(JSON.stringify(t)!==JSON.stringify([[2,p],[2,p],[1,1]]))throw Error(JSON.stringify(t));
 console.log({p,N,unmodified:t[0],singleShear:t[1],coupledShear:t[2]});
}
for(let p of [3,5,7,11])test(p);
function replaced(p,d){
 const mod=x=>(x%p+p)%p, B=2*p, words=[[],[]];
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){
  for(let t=0;t<2;t++) words[t].push(1+x+B*y+B**2*mod(x*x+t*d*y*y)+B**3*mod((1-t)*y*y+2*t*x*y));
 }
 const max=v=>{const m=new Map();let k=0;for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){
 let s=v[i]+v[j],n=(m.get(s)??0)+1;m.set(s,n);k=Math.max(k,n);
 }return k;};
 if(max(words[0])!==2||max(words[1])!==1)throw Error('same-size replacement failed');
 console.log({p,d,points:p*p,bound:B**4,oldCap:2,newCap:1});
}
for(let p of [3,5,7,11,13]){const sq=new Set(Array.from({length:p},(_,x)=>x*x%p));let d=1;while(sq.has(d))d++;replaced(p,d);}
