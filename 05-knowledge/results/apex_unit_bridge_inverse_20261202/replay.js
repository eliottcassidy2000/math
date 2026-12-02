'use strict';
const ok=(a,msg)=>{if(!a)throw Error(msg);};
const w=d=>d===1?2:2**(d-1);
function F(n){const j=Math.floor(n/2);return n===0?0:F(j)+(n%2?0:j+j%2);}
const digits=n=>[...n.toString(2)].map(Number);
function H(b){let s=1;for(let i=0;i<b.length;i++)if(b[i])for(let j=i+1;j<b.length;j++)if(!b[j])s+=w(j-i);return s;}
function toggled(b,S){const t=b.slice();for(const i of S)t[i]^=1;return t;}
function dp(b,cycle){
 const a=b.length,n=a+1,M=1<<n,d=new Float64Array(M*n),arc=(i,j)=>i===a?b[j]:j===a?1-b[i]:i<j;
 if(cycle)d[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(d[s*n+i])
  for(let j=0;j<n;j++)if(!(s&(1<<j))&&arc(i,j))d[(s|(1<<j))*n+j]+=d[s*n+i];
 let sum=0;for(let i=0;i<n;i++)if(!cycle||(i!==a&&arc(i,a)))sum+=d[(M-1)*n+i];return sum;
}
function cube(b,A,B,p,direct=false){
 const h=H(b),g=H(toggled(b,A))-h,j=H(toggled(b,B))-h;
 if(!g||!j)return false;
 for(let a=0;a<2;a++)for(let t=0;t<2;t++)for(let c=0;c<2;c++){
  const d=toggled(b,[...(a?A:[]),...(t?B:[]),...(c?[p]:[])]),z=h+a*g+t*j+2*c;
  if(H(d)!==z)return false;
  if(direct)ok(dp(d,false)===z&&dp(d,true)===1,'independent subset DP');
 }
 return true;
}
for(let k=1;k<=1200;k++){
 let starts=new Set();
 for(let e=0;e<2;e++)for(let f=0;f<2;f++){
  const u=2*k+2-f,v=2*k-e,p=digits(u).length,b=[...digits(u),1,...digits(v).reverse().map(x=>1-x)];
  const h=1+F(u)+F(v)+2*u*v+2*k;starts.add(h);
  ok(H(b)===h&&H(toggled(b,[p]))===h+2,'unit-bridge formula');
  ok(Math.floor(Math.sqrt(h/8))===k,'band inverse');
  const s=k%4===1?1:k%4===2?-1:0;
  if(k>=5&&s)ok(cube(b,[p,p+3*s],[p+s,p+2*s],p,k<=6),'protected construction');
 }
 ok(starts.size===(k===5?3:4),'count of starts');
}
let hits=0;
for(let n=3;n<=11;n++)for(let m=0;m<(1<<(n-2));m++){
 const b=[1,...Array.from({length:n-2},(_,i)=>m>>i&1),0];
 for(let p=1;p<n-1;p++)if(b[p]&&H(toggled(b,[p]))===H(b)+2){
  const U=b.slice(0,p).reduce((s,x)=>2*s+x,0),V=b.slice(p+1).reverse().reduce((s,x)=>2*s+1-x,0),k=Math.ceil(V/2);
  const pairs=[];for(let i=1;i<n-1;i++)for(let j=i+1;j<n-1;j++)pairs.push([i,j]);
  let found=0;
  for(let i=0;i<pairs.length;i++)for(let j=0;j<i;j++)if(!pairs[i].some(x=>pairs[j].includes(x))&&cube(b,pairs[i],pairs[j],p))found++;
  const want=Number(k>=5&&(k%4===1||k%4===2));
  ok(found===want&&Math.ceil(U/2)===k+1,'exhaustive small spine census');hits+=found;
 }
}
console.log('4800 inverse tests, independent subset DP on the first protected bands, and exact small-spine audit: '+hits+' cubes.');
