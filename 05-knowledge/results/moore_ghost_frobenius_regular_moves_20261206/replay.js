'use strict';
const m=x=>((x%5)+5)%5, inv=a=>[0,1,3,2,4][a];
const V=Array.from({length:50},(_,i)=>i), R=[0,1,2,3,4];
const idx=(s,x,y)=>25*s+5*x+y;
const dec=i=>[Math.floor(i/25),Math.floor(i%25/5),i%5];
const ok=(v,s)=>{if(!v)throw Error(s);};
function adj(i,j){
 const [s,x,y]=dec(i), [t,k,b]=dec(j);
 if(s===t)return x===k&&[s+1,4-s].includes(m(y-b));
 return s===0?m(y-k*x-b)===0:adj(j,i);
}
const D=V.map(i=>V.filter(j=>adj(i,j)));
for(const i of V)for(const j of V)
 ok(D[i].filter(k=>D[j].includes(k)).length===(i===j?7:adj(i,j)?0:1),'Moore');
const G=R.slice(1).flatMap(a=>R.map(c=>[a,c]));
function act([a,c],i){
 const [s,x,y]=dec(i);
 return s===0?idx(s,m(a*x+c),y):idx(s,m(x*inv(a)),m(y-x*inv(a)*c));
}
for(const g of G)for(const i of V)for(const j of V)ok(adj(i,j)===adj(act(g,i),act(g,j)),'automorphism');
for(const [a,c] of G)for(const [b,d] of G)for(const i of V)
 ok(act([a,c],act([b,d],i))===act([m(a*b),m(a*d+c)],i),'group law');
for(const i of V)ok(new Set(G.map(g=>act(g,i))).size===(i<25?5:i<30?1:20),'orbit');
let N=1;
for(let x=0;x<3;x++)for(let y=0;y<3;y++)N+=Number((y*y+y-x*x*x+x*x)%3===0);
let t=4-N,u=2;
ok(t===-1,'base trace');
for(let i=2;i<=3;i++)[u,t]=[t,-t-3*u];
ok(t===8&&28-t===20,'extension trace');
function S(x){x=3*x-1;while(!(x%2))x/=2;return x;}
ok(S(5)===7&&S(7)===5&&S(27)===5,'ghost');
ok((5*5+3)/4===7&&27-20===7,'arithmetic');
console.log('Moore graph, affine subgroup and all orbits, cubic trace and ghost edges verified.');
