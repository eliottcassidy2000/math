
const ok=(b,s)=>{if(!b)throw Error(s)};
const E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[5+i,5+(i+2)%5],[i,5+i]);
const norm=a=>a.reduce((s,x)=>s+x*x,0);
const mod=(a,m)=>(a%m+m)%m;
const add=(a,b)=>a+b;
function lift(s,m,n){
 const X=2*m+n,Y=-m+2*n,x=[0],y=Array(5).fill(0);
 const j=s.reduce((a,t,i)=>a+i*t,0);
 ok(s.reduce(add,0)===0&&mod(X-j,5)===0,'lattice input');
 for(let i=1;i<5;i++)x[i]=x[i-1]-s[i];
 for(let i=2;i%5;i+=2)y[i%5]=y[(i-2)%5]+s[i%5];
 let dx=(X-x.reduce(add,0))/5,dy=(Y-y.reduce(add,0))/5;
 for(let i=0;i<5;i++){x[i]+=dx;y[i]+=dy;}
 ok([...x,...y].every(Number.isInteger),'integrality');
 for(let i=0;i<5;i++)ok(x[i]-x[(i+4)%5]+s[i]===0&&y[i]-y[(i+3)%5]-s[i]===0,'Kirchhoff');
 ok(norm(x)+norm(y)===norm(s)+m*m+n*n,'orthogonal identity');
 return [x,y];
}
for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++)for(let d=-2;d<=2;d++){
 let s=[a,b,c,d,-a-b-c-d],m=a-c,n=mod(s.reduce((z,x,i)=>z+x*i,0)-2*m,5)+5*b;
 lift(s,m,n);
}
const ss=[0,-2,2,14,-14],[x,y]=lift(ss,4,5);
ok(norm(ss)===400&&norm(x)+norm(y)===441&&norm(ss)+norm(x)+norm(y)===841,'20-21-29');
let witnesses=0;
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++)for(let d=-4;d<=4;d++){
 let e=a+b+c+d,A=[a,b,-a-b,c,d,-c-d,-a-c,-b-d,e];
 if(norm(A)===16&&a*a+d*d+e*e===9)witnesses++;
}
ok(witnesses===12,'3-4-5 marked matrix solutions');
const Z=[[-2,0,2],[1,-1,0],[1,1,-2]];
ok(Z.every(r=>r.reduce(add,0)===0)&&Z[0].every((_,j)=>Z[0][j]+Z[1][j]+Z[2][j]===0),'flow matrix');
let removed=E.filter(([u,v])=>u&&v);
const B=[2,8,9],C=[3,7,6],twos=new Set();
for(let z of [1,4,5]){
 let a=removed.filter(e=>e.includes(z)).map(e=>e.find(i=>i!==z));
 ok(a.length===2,'degree two');
 removed=removed.filter(e=>!e.includes(z));removed.push(a);
 twos.add(a.sort((x,y)=>x-y).join());
}
ok(removed.length===9&&B.every((i,k)=>C.every((j,l)=>removed.some(e=>e.includes(i)&&e.includes(j))&&twos.has([i,j].sort((x,y)=>x-y).join())===(l===[2,1,0][k]))),'K33 matching');
let match=0;
function matchings(V,F){
 if(!V.length){match++;let R=E.filter((_,i)=>!F.includes(i)),s=Array(10).fill(-1),j=0,c=[];
 for(let u=0;u<10;u++)if(s[u]<0){let q=[u];s[u]=j++;for(let v of q)for(let e of R.filter(T=>T.includes(v))){let w=e.find(a=>a!==v);if(s[w]<0){s[w]=s[v];q.push(w);}}c.push(q.length);}
 ok(c.join()==='5,5','two pentagons');
 const A=Array(10);F.forEach((e,i)=>{for(let v of E[e])A[v]=i;});
 const Q=new Set(R.map(([u,v])=>[A[u],A[v]].sort().join()));
 ok(Q.size===10&&[...Q].every(e=>e[0]!==e[2]),'K5 contraction');return;
 }
 const [u,...Y]=V;for(let i=0;i<E.length;i++)if(E[i].includes(u)&&Y.includes(E[i].find(x=>x!==u)))matchings(Y.filter(x=>!E[i].includes(x)),F.concat(i));
}
matchings(Array.from({length:10},(_,i)=>i),[]);
ok(match===6,'six matchings');
let c6=0,c8=0;
for(let i=0;i<5;i++){
 const q=Array.from({length:5},(_,j)=>j).filter(j=>j!==i);
 for(let C of [[q[0],q[1],q[2],q[3]],[q[0],q[1],q[3],q[2]],[q[0],q[2],q[1],q[3]]]){
  let p=C.map((u,k)=>[1,4].includes(mod(u-C[(k+1)%4],5)));
  let h=p.filter((v,k)=>v!==p[(k+1)%4]).length;c6+=+(h===2);c8+=+(h===4);
 }
}
ok(c6===10&&c8===5,'square lifts');
console.log('6 sheets; 10 hexagonal and 5 octagonal lifts; 12 small flow matrices; Petersen-flow 20-21-29:',x,y);
