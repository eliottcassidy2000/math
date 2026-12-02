'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const mod=(x,p)=>(x%p+p)%p;
function system(n,edges){
 const a=Array.from({length:n},()=>new Set());for(const [u,v] of edges){a[u].add(v);a[v].add(u);}
 return {n,edges,a};
}
function moore(G,d){
 ok(G.n===1+d*d&&G.a.every(x=>x.size===d),'Moore order and degree');
 for(let i=0;i<G.n;i++)for(let j=i+1;j<G.n;j++){
  let k=Number(G.a[i].has(j));for(const v of G.a[i])if(G.a[j].has(v))k++;
  ok(k===1,'unique short route');
 }
}
function sign(G,p){
 let r=0;
 ok(new Set(p).size===G.n&&p.length===G.n,'bijection');
 for(const [u,v] of G.edges){
  ok(G.a[p[u]].has(p[v]),'automorphism');if(p[u]>p[v])r^=1;
 }
 return r;
}
const labels=Array.from({length:5},(_,i)=>i),sets=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)sets.push([i,j]);
const K=sets.flatMap((a,i)=>sets.flatMap((b,j)=>i<j&&a.every(x=>!b.includes(x))?[[i,j]]:[]));
const pet=system(10,K);moore(pet,3);
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const p=labels.map(x=>x===i?j:x===j?i:x);
 const v=sets.map(a=>sets.findIndex(b=>[...a].map(x=>p[x]).every(x=>b.includes(x))));
 ok(sign(pet,v)===0,'Petersen transposition');
}
const pent=system(5,[[0,1],[1,2],[2,3],[3,4],[0,4]]);
moore(pent,2);ok(sign(pent,[0,4,3,2,1])===1,'pentagon odd');
const id=(b,i,x)=>b*25+5*mod(i,5)+mod(x,5);
const decode=v=>[Number(v>=25),Math.floor(v%25/5),v%5];
function arcs(v,w){
 const [b,i,x]=decode(v),[c,j,y]=decode(w);
 if(b===c)return i===j&&[b?2:1,b?3:4].includes(mod(y-x,5));
 if(b)return arcs(w,v);
 return mod(x+i*j,5)===y;
}
const E=[];
for(let v=0;v<50;v++)for(let w=v+1;w<50;w++)if(arcs(v,w))E.push([v,w]);
const hs=system(50,E);moore(hs,7);
const perm=f=>Array.from({length:50},(_,v)=>f(...decode(v)));
const P=[
 perm((b,i,x)=>b?id(b,i,x+i):id(b,i+1,x)),
 perm((b,i,x)=>b?id(b,i+1,x):id(b,i,x-i)),
 perm((b,i,x)=>id(b,i,x+1)),
 perm((b,i,x)=>id(1-b,b?3*i:i,2*x))
];
for(const p of P)ok(sign(hs,p)===0,'HS generator sign');
const orb=new Set([0]),queue=[0];
for(let i=0;i<queue.length;i++)for(const p of P)if(!orb.has(p[queue[i]])){orb.add(p[queue[i]]);queue.push(p[queue[i]]);}
ok(orb.size===50,'positive subgroup is transitive');
const d=57,n=1+d*d,head=i=>1+i,leaf=(i,x)=>1+d+i*(d-1)+x;
const radial=[];
for(let i=0;i<d;i++){radial.push([0,head(i)]);for(let x=0;x<d-1;x++)radial.push([head(i),leaf(i,x)]);}
function lift(p){let v=[0];for(let i=0;i<d;i++)v.push(head(p[i]));for(let i=0;i<d;i++)for(let x=0;x<d-1;x++)v.push(leaf(p[i],x));return v;}
const S=Array.from({length:d},(_,i)=>i);[S[0],S[1]]=[S[1],S[0]];
const one=system(n,[...radial,[leaf(0,0),leaf(1,0)]]);
ok(sign(one,lift(S))===1,'lift of odd K2 forest');
const both=system(n,[...radial,[leaf(0,0),leaf(2,0)],[leaf(1,0),leaf(2,0)]]);
ok(sign(both,lift(S))===0,'lift of even P3 forest');
const all=system(n,[...radial,...Array.from({length:d-1},(_,x)=>[leaf(0,x),leaf(1,x)])]);
ok(sign(all,lift(S))===0,'whole even-sized interface once glued');
const m=n*d/2,p=d*(d-1)**2/2;
ok(m===92625&&p===89376&&m*(d-1)**2/5===58094400,'degree-57 arithmetic');
console.log('C5 odd; Petersen and Hoffman–Singleton even; odd and even rooted forest lifts and degree-57 arithmetic passed.');
