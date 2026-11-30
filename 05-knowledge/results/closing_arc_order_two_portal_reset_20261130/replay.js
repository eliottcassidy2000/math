'use strict';
const A=require('node:assert/strict');
const rng=n=>Array.from({length:n},(_,i)=>i);
const key=(a,b)=>a<b?a+','+b:b+','+a;
const perms=a=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[v,...w])):[[]];
function put(E,u,v){let k=key(u,v);if(E.has(k))A.equal(E.get(k),u);E.set(k,u);}
function check(E,p){return p.slice(1).every((v,i)=>E.get(key(p[i],v))===p[i]);}
function portal(sp,E){
 const m=sp.length,x=m,y=m+1;
 for(let i=0;i<m;i++){
  if(i<m-1)put(E,x,sp[i]);else put(E,sp[i],x);
  if(i>0)put(E,sp[i],y);else put(E,y,sp[i]);
 }
 put(E,x,y);
 A(check(E,[x,y,...sp,x]));
 return (i,j)=>[...sp.slice(j),x,...sp.slice(i+1,j),y,...sp.slice(0,i+1)];
}
let count=0;
for(let m=3;m<=65;m++){
 let sp=rng(m),E=new Map();
 for(let i=1;i<m;i++)put(E,i-1,i);
 let f=portal(sp,E);A.equal(E.size,3*m);
 for(let i=0;i<m;i++)for(let j=i+2;j<m;j++){
  let p=f(i,j);A(check(E,p));A.equal(new Set(p).size,m+2);A.equal(p[0],j);A.equal(p.at(-1),i);
  A(!E.has(key(i,j)));count++;
 }
}
const E=new Map();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 if(key(i,j)==='1,3'||key(i,j)==='2,5')continue;
 if(key(i,j)==='0,2'||key(i,j)==='0,5')put(E,j,i);else put(E,i,j);
}
A(check(E,[1,2,4,5,0,3]));
A(!perms([0,1,3,4]).some(p=>check(E,[2,...p,5])));
for(let [b,p] of [[0,[2,0,1,3,4,5]],[1,[2,0,3,1,4,5]]]){
 let F=new Map(E);if(b)put(F,3,1);else put(F,1,3);
 A(check(F,p));A(!F.has('2,5'));
}
const J=new Map(),paths=[[0,1,2,3],[1,3,0,2]];
for(let p of paths)for(let i=1;i<p.length;i++)put(J,p[i-1],p[i]);
A.equal(J.get('0,3'),3);A.equal(J.get('1,2'),1);
let resets=0,requested=0;
let ps=perms(rng(4)),pairs=['0,1','0,2','0,3','1,2','1,3','2,3'];
for(let mask=0;mask<4**pairs.length;mask++){
 let S=new Set(),D=new Map();for(let i=0;i<pairs.length;i++){
  let x=mask>>2*i&3,[a,b]=pairs[i].split(',').map(Number);
  if(x===1)put(D,a,b);if(x===2)put(D,b,a);if(x===3)S.add(pairs[i]);
 }
 if(!S.size)continue;
 const safe=(a,b)=>!S.has(key(a,b))&&(!D.has(key(a,b))||D.get(key(a,b))===a);
 const cuts=ps.map(p=>p.slice(1).reduce((z,b,i)=>z+Number(!safe(p[i],b)),0));
 const cut=Math.min(...cuts),o=ps[cuts.indexOf(cut)];
 let sp=[o[0]],next=4;
 for(let i=1;i<o.length;i++){if(!safe(o[i-1],o[i]))sp.push(next++);sp.push(o[i]);}
 A.equal(sp.length,4+cut);A.equal(next,sp.length);
 for(let i=1;i<sp.length;i++)put(D,sp[i-1],sp[i]);
 const frame=portal(sp,D);A.equal(sp.length+2-4,cut+2);
 for(let e of S){
  let [a,b]=e.split(',').map(Number),i=sp.indexOf(a),j=sp.indexOf(b);
  if(i>j)[i,j]=[j,i];A(j-i>1);A(!D.has(e));let w=frame(i,j);A(check(D,w));A.equal(new Set(w).size,sp.length+2);requested++;
 }
 resets++;
}
console.log(count+' spine witnesses checked on orders 5 through 67.');
console.log('Four-site dependency loop and six-site adaptive fork checked.');
console.log(resets+' arbitrary prescribed four-site resets, '+requested+' requested bits preserved.');
