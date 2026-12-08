"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m)};
function make(n,j,a,b,x,y){
 const same=(u,v,c,d)=>u===c&&v===d||u===d&&v===c;
 return (u,v)=>Boolean(Boolean(u===n-1&&v===0||u<v&&!(u===0&&v===n-1))^Boolean(x&&same(u,v,0,j))^Boolean(y&&same(u,v,a,b)));
}
function paths(L,A,P=[],out=[]){if(!L.length)out.push(P.join(","));else for(const i of L)if(!P.length||A(P.at(-1),i))paths(L.filter(v=>v!==i),A,[...P,i],out);return out;}
function compare(n,j,a,b,y){
 const A=make(n,j,a,b,0,y),B=make(n,j,a,b,1,y),L=R(n);
 const P=paths(L,A),Q=paths(L,B),p=new Set(P),q=new Set(Q);
 return {counts:[P.length,Q.length],lose:P.filter(w=>!q.has(w)),gain:Q.filter(w=>!p.has(w)),types:[A,B].map(f=>[0,j,a,b].map(u=>[0,j,a,b].filter(v=>f(u,v)).length).sort().join(""))};
}
for(let n=5;n<=9;n++)for(let y=0;y<2;y++){
 const q=compare(n,n-3,n-2,n-1,y),gain=2**(n-4)-y,loss=2-y,base=1+2**(n-2-y);
 ck(q.gain.length===gain&&q.lose.length===loss&&q.counts[0]===base&&q.counts[1]===base+gain-loss,"general formula");
 ck(q.types.join()===(y?"0222,0123":"1122,1113"),"four-card chamber");
}
for(const [a,b,ts] of [[4,5,"17,19,9,11"],[2,4,"17,19,27,29"],[1,4,"17,19,37,37"]]){
 const q=[0,1].map(y=>compare(6,3,a,b,y));
 ck(q.flatMap(x=>x.counts).join()===ts,"counts");
 ck(new Set(q.flatMap(x=>x.types)).size===4,"four distinct");
 console.log({a,b,q});
}
