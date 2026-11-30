'use strict';
const A=require('node:assert/strict');
const range=n=>Array.from({length:n},(_,i)=>i);
function macro(r,s,t){
 const m=r/3,g=Math.floor(s/m),d=(Math.floor(t/m)-g+3)%3;
 const parts=range(3).map(k=>range(m).map(j=>((g+k)%3)*m+j));
 let cnt=d===2?[m,m,m]:d===1?[m,m,m-1]:[m,m-1,m-1], ord=[];
 for(let q=0;cnt.some(x=>x);q=(q+1)%3){A(cnt[q]>0);ord.push(q);cnt[q]--;}
 for(let q=0;q<3;q++){
  const p=parts[q];
  if(p.includes(s)){p.splice(p.indexOf(s),1);p.unshift(s);}
  if(p.includes(t)){p.splice(p.indexOf(t),1);p.push(t);}
 }
 let out=[];
 for(let i=0;i<ord.length;i++){let q=ord[i],p=parts[q];out.push(p.shift());
 if(p.length>(ord.slice(i+1).filter(x=>x===q).length))out.push(p.shift());}
 A.equal(new Set(out).size,r);A.equal(out[0],s);A.equal(out.at(-1),t);
 for(let i=1;i<r;i++){let x=out[i-1],y=out[i],p=Math.floor(x/m),q=Math.floor(y/m);
 A(p===q?x<y:(q-p+3)%3===1);}
 return out;
}
let total=0;
for(let r of [6,9,12])for(let b of [3,6,9]){
 let f=new Set(),D=(x,y)=>x+','+y, n=r*b;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)
 if((x/b|0)!==(y/b|0)&&x%b>0&&x%b<b-1&&y%b>0&&y%b<b-1)f.add(D(x,y));
 A.equal(f.size,r*(r-1)/2*(b-2)**2);
 let arc=(x,y)=>{let i=x/b|0,j=y/b|0;
 if(i===j)return y%b===(x%b+1)%b;
 let p=Math.floor(i/(r/3)),q=Math.floor(j/(r/3));
 return (x%b===b-1||y%b===0)&&(p===q?i<j:(q-p+3)%3===1);
 };
 for(let key of f){let [x,y]=key.split(',').map(Number),M=macro(r,x/b|0,y/b|0),w=[];
  for(let k=0;k<r;k++){let e=k===0?x%b:k===r-1?(y%b+1)%b:0;
  for(let j=0;j<b;j++)w.push(M[k]*b+(e+j)%b);}
  A.equal(w[0],x);A.equal(w.at(-1),y);A.equal(new Set(w).size,n);
  for(let j=1;j<n;j++){let x=w[j-1],y=w[j];A(!f.has(D(Math.min(x,y),Math.max(x,y))));A(arc(x,y));}
  total++;
 }
}
console.log(total+' Hamilton frames with separate free closing arcs.');
function carry(w){let c=0n,j=0n,m=0n;for(let v of w){if(v==='O'){c=3n*c+2n**j;m++;}j++;}return [c,m];}
let prefix='OEEO', q=3n, r=1n, [C,a]=carry(prefix),h=BigInt(prefix.length);
let paired=0,oddCells=0,multi=0,sample=null;
for(let L=0;L<=14;L++){
 let F=new Map();
 for(let i=0;i<2**L;i++){
  const w=range(L).map(j=>i>>j&1?'O':'E').join(''),[c,m]=carry(w);
  const u=q*3n**(a+m),k=[m,c%u].join();
  if(!F.has(k))F.set(k,[]);F.get(k).push([w,c,m]);}
 for(let v of F.values()){
  let d=v.length, out=0,consumed=0;
  for(let j=0;(1<<j)<=d;j++)if(d>>j&1){consumed+=1<<j;out+=(1<<j)*j;}
  A.equal(consumed,d);if(d>=4)multi++;
  if(d%2)oddCells++;
  for(let i=0;i+1<d;i+=2){
  let [w,c,m]=v[i],[v2,c2]=v[i+1],u=q*3n**(a+m),B=2n**(h+BigInt(L));
  const C1=3n**m*C+2n**h*c,C2=3n**m*C+2n**h*c2;
  A.equal((C1-C2)%u,0n);
  const y=C1+3n**(a+m)*r; // choose common terminal via inverse of B modulo u
  function inv(a,b){let u=0n,v=1n,M=b;while(a){const q=b/a;[b,a]=[a,b%a];[u,v]=[v,u-q*v];}A.equal(b,1n);return (u%M+M)%M;}
  let Y=y*inv(B%u,u)%u+u;
  while(B*Y<=C1||B*Y<=C2)Y+=u;
  for(const [ww,c] of [[w,C1],[v2,C2]]){
   const den=3n**(a+m);A.equal((B*Y-c)%den,0n);
   let x=(B*Y-c)/den;A.equal(x%q,r);A(x>0n);
   for(const E of prefix+ww){A.equal(x%2n,E==='O'?1n:0n);x=x%2n?(3n*x+1n)/2n:x/2n;}A.equal(x,Y);
  }
  if(!sample)sample=[prefix+w,prefix+v2,String((B*Y-C1)/3n**(a+m)),String((B*Y-C2)/3n**(a+m)),String(Y)];
  paired++;
  }
 }
}
console.log(paired+' exact continuation pairs, '+multi+' instances of cells with at least four histories.');
console.log('First sample (two words, two starts, common endpoint): '+sample.join(' '));
