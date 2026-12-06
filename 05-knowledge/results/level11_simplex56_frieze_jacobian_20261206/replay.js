'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
const F=[0,1,2,3,4,5,6,7], m=x=>((x%7)+7)%7,inv=[0,1,4,5,2,3,6];
const mob=([a,b,c,d])=>F.map(x=>x===7?(c===0?7:m(a*inv[c])):m(c*x+d)===0?7:m((a*x+b)*inv[m(c*x+d)]));
const pi=mob([0,-3,1,-1]), U=mob([1,1,0,1]);
const comp=(f,g)=>g.map(x=>f[x]), finv=f=>F.map(x=>f.indexOf(x));
const K=comp(comp(comp(pi,U),finv(pi)),finv(U));
ok(K.some((x,i)=>x!==i),'commutator');
const seen=new Map([[F.join(),F]]),stack=[F];
for(let i=0;i<stack.length;i++)for(const g of [pi,U]){const v=comp(g,stack[i]);if(!seen.has(v.join())){seen.set(v.join(),v);stack.push(v)}}
ok(seen.size===336,'PGL');
function subsets(S,k){if(!k)return [[]];return S.flatMap((x,i)=>subsets(S.slice(i+1),k-1).map(q=>[x,...q]))}
const canon=q=>q.toSorted((a,b)=>a-b).join();
function lens(A,p){const idx=new Map(A.map((x,j)=>[x,j])),done=new Set(),L=[];
 for(let j=0;j<A.length;j++)if(!done.has(j)){let i=j,n=0;do{done.add(i);i=idx.get(p(A[i]));n++;}while(i!==j);L.push(n);}
 return L.sort((x,y)=>x-y);
}
const B=subsets(F,3).map(canon), on=(p,s)=>canon(s.split(',').map(x=>p[+x]));
ok(lens(B,s=>on(pi,s)).join()==='8,8,8,8,8,8,8','8 clock');
ok(lens(B,s=>on(U,s)).join()==='7,7,7,7,7,7,7,7','7 clock');
const G=stack.filter(p=>on(p,'0,1,7')==='0,1,7');
ok(G.length===6,'triangle stabilizer');
const Q=[2,3,4,5,6], V=subsets(Q,2);
function orbit(G,f,x){return new Set(G.map(p=>f(p,x))).size}
ok(orbit(G,(p,x)=>p[x],2)===3&&orbit(G,(p,x)=>p[x],3)===2,'3+2 complement');
const adj=(a,b)=>V[a].every(x=>!V[b].includes(x));
function pm(S){if(!S.length)return [[]];const a=S[0];return S.slice(1).filter(b=>adj(a,b)).flatMap(b=>pm(S.filter(x=>x!==a&&x!==b)).map(q=>[[a,b],...q]));}
const md=p=>p.map(canon).sort().join('|'),P=pm(F.concat([8,9])).map(md);
function mp(g,p){const w=V.map(v=>V.findIndex(q=>canon(q)===on(g,canon(v))));return md(p.split('|').map(e=>e.split(',').map(x=>w[+x])));}
ok(P.length===6&&P.every(z=>orbit(G,mp,z)===3),'matching orbits');
const j=V.findIndex(v=>canon(v)==='3,5'), N=V.map((v,i)=>i).filter(i=>adj(i,j)),tail=V.map((v,i)=>i).filter(i=>i!==j&&!N.includes(i));
for(const x of tail)for(const y of tail)if(x!==y){
 const opposite=[3,5].some(a=>V[x].includes(a)!==V[y].includes(a));
 ok((adj(x,y)||N.some(z=>adj(x,z)&&adj(y,z)))===opposite,'suppression');
}
console.log('Projective group, 56 slots, stabilizer, matching and K33 checks passed.');
