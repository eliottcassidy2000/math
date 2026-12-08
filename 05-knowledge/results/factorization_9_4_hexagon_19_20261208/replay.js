'use strict';
const ck=(x,m)=>{if(!x)throw Error(m)};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m);
const range=n=>Array.from({length:n},(_,i)=>i),mod=(x,n)=>(x%n+n)%n;
const edge=(x,y)=>6*Math.min(x,y)+Math.max(x,y);
function gen(S){if(!S.length)return [[]];const [a,...t]=S;return t.flatMap(b=>gen(t.filter(x=>x!==b)).map(R=>[edge(a,b),...R].sort((x,y)=>x-y)));}
const M=gen(range(6)),F=[], disj=(a,b)=>a.every(x=>!b.includes(x));
function collect(p,S){if(S.length===5){F.push(S);return;}for(let i=p;i<M.length;i++)if(S.every(j=>disj(M[i],M[j])))collect(i+1,S.concat(i));}
collect(0,[]);eq([M.length,F.length],[15,6],'factor counts');
eq(M.map((m,i)=>F.filter(f=>f.includes(i)).length),range(15).map(()=>2),'two factors');
eq(F.map((f,i)=>F.map((g,j)=>f.filter(x=>g.includes(x)).length)),F.map((_,i)=>F.map((__,j)=>i===j?5:1)),'Gram');
function perm(S){return S.length?S.flatMap(x=>perm(S.filter(y=>y!==x)).map(w=>[x,...w])):[[]];}
function act(p){const idx=M.map(m=>M.findIndex(n=>n.join()===m.map(e=>edge(p[Math.floor(e/6)],p[e%6])).sort((x,y)=>x-y).join()));return F.map(f=>F.findIndex(g=>g.join()===f.map(i=>idx[i]).sort((x,y)=>x-y).join()));}
function type(a){const seen=new Set(),T=[];for(let i=0;i<a.length;i++)if(!seen.has(i)){let x=i,k=0;do{k++;seen.add(x);x=a[x];}while(x!==i);T.push(k);}return T.sort((x,y)=>x-y);}
const P=perm(range(6)),out=P.map(act);
eq(new Set(out.map(a=>a.join())).size,720,'faithful');
eq(type(act([1,0,2,3,4,5])),[2,2,2],'outer sign');
eq(type(P[out.findIndex(a=>a.every((x,i)=>x===(i+4)%6))]),[1,1,1,3],'single lifted 3-cycle');
for(const n of [13,19,247]){const E=x=>mod(x*((n+1)/2),n), O=x=>E(3*x+1);
 for(const x of range(n)){const power=(f,k,y)=>{for(let j=0;j<k;j++)y=f(y);return y;};
 eq(O(O(power(E,6,x))),mod(x+5*((n+1)/2)**2,n),'carry');
 }}
const N=[[-1,2],[-124,1]],mul=(a,b)=>a.map((row,i)=>row.map((_,j)=>mod(a[i][0]*b[0][j]+a[i][1]*b[1][j],247)));
eq(mul(N,N),[[0,0],[0,0]],'Ihara nilpotent');
eq([0,1,2,3,4,5].map(k=>{
 const Pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(k===0||(mod(i+k,6)===j&&mod(j+k,6)===i))Pairs.push([i,j]);
 return Pairs.length-(k===0?6:0);
}),[9,0,0,3,0,0],'Fourier kernel traces');
console.log('Factorizations, outer action, translated modular routes and Ihara block pass.');