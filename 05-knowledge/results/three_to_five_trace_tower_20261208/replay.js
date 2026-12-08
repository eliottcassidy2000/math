'use strict';
const ck=(x,m)=>{if(!x)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m),R=n=>Array.from({length:n},(_,i)=>i);
const P=S=>S.length?S.flatMap(x=>P(S.filter(y=>y!==x)).map(w=>[x,...w])):[[]];
const triangle=new Set(['01','13','30']),T=P([0,1,3]).filter(w=>triangle.has(w[0]+''+w[1])&&triangle.has(w[1]+''+w[2]));
function paths(E){return P(R(4)).filter(w=>w.slice(0,-1).every((x,i)=>E.has(x+''+w[i+1])));}
for(const k of R(8)){
 const E=new Set(triangle);[0,1,3].forEach((x,i)=>E.add(k>>i&1?'2'+x:x+'2'));
 const V=paths(E),d=V.map(w=>w.filter(x=>x!==2).join(''));
 ck(d.every(x=>T.some(w=>w.join('')===x)),'deletion legal');
 eq(T.map(w=>d.filter(x=>x===w.join('')).length).sort(),k===0||k===7?[1,1,1]:[1,2,2],'all extensions');
}
const W=paths(new Set(['01','02','12','13','23','30']));
const left=w=>w.filter(v=>v!==1).join(''),rightA=w=>w.filter(v=>v!==2).join('');
const rightB=w=>''+(+(w.indexOf(0)<w.indexOf(1)))+(+(w.indexOf(1)<w.indexOf(2)));
function hist(f){const M=new Map;for(const w of W)M.set(f(w),(M.get(f(w))||0)+1);return M;}
for(const [f,same] of [[rightA,true],[rightB,false]]){
 const L=hist(left),D=hist(f);
 eq([...D.values()].sort(),[1,2,2],'margins');
 ck(new Set(W.map(w=>left(w)+'/'+f(w))).size===5,'joint separation');
 ck(W.some(w=>L.get(left(w))===1&&D.get(f(w))===1)===same,'exceptional match');
}
function field(n,poly){return (a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&n)a^=poly;}return z;};}
for(const [q,poly] of [[2,7],[4,19]]){
 const mul=field(q*q,poly),pow=(a,k)=>{let y=1;while(k--)y=mul(y,a);return y;};
 const K=R(q*q).filter(x=>pow(x,q)===x),theta=R(q*q).find(x=>(pow(x,q)^x)===1);
 for(const a of K)for(const b of K){let x=a^mul(b,theta);eq(pow(x,q),x^b,'converse shear');}
 const g=R(q*q).find(x=>x&&R(q*q-2).every(i=>pow(x,i+1)!==1));
 const encode=x=>Math.min(...K.filter(Boolean).map(y=>mul(x,y)));
 eq(new Set(R(q+1).map(i=>encode(pow(g,i)))).size,q+1,'Singer cycle');
}
console.log('All eight extensions, both joint diagrams, and the finite-field mirrors pass.');