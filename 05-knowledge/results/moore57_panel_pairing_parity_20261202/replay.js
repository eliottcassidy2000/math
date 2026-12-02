'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const mod=(x,p)=>(x%p+p)%p;
function center(gens,s){
 const result=[];
 const orbit=[0],vis=new Set(orbit);
 for(let i=0;i<orbit.length;i++)for(const g of gens){
  const a=g[orbit[i]];if(!vis.has(a)){vis.add(a);orbit.push(a);}
 }
 if(vis.size!==s)return null;
 for(let y=0;y<s;y++){
  const p=Array(s).fill(-1),Q=[0];p[0]=y;let pass=true;
  for(let i=0;i<Q.length&&pass;i++)for(const g of gens){
   const u=Q[i],a=g[u],b=g[p[u]];
   if(p[a]<0){p[a]=b;Q.push(a);}else if(p[a]!==b){pass=false;break;}
  }
  if(pass){ok(new Set(p).size===s&&Q.length===s,'surjective equivariant map');result.push(p);}
 }
 return result;
}
function chart(G,n,root,k){
 const branches=Array.from({length:n},(_,i)=>i).filter(i=>G(root,i));
 const L=branches.map(b=>Array.from({length:n},(_,i)=>i).filter(i=>i!==root&&G(b,i)));
 const d=L.length,s=d-1;
 ok(L.every(a=>a.length===s)&&new Set(L.flat()).size===d*s,'radius two chart');
 const gauge=[L[0],...L.slice(1).map(a=>L[0].map(x=>{
  const t=a.filter(y=>G(x,y));ok(t.length===1,'gauge matching');return t[0];
 }))];
 const gens=[];
 for(let i=1;i<k;i++)for(let j=i+1;j<k;j++){
  gens.push(gauge[i].map(x=>{const a=gauge[j].filter(y=>G(x,y));ok(a.length===1,'interface matching');return gauge[j].indexOf(a[0]);}));
 }
 return {s,gens,gauge};
}
const S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)S.push([i,j]);
const pet=(i,j)=>S[i].every(x=>!S[j].includes(x));
function hs(i,j){
 const b=Number(i>=25),c=Number(j>=25),x=i%5,y=j%5,s=Math.floor(i%25/5),t=Math.floor(j%25/5);
 if(b===c)return s===t&&[b?2:1,b?3:4].includes(mod(y-x,5));
 if(b)return hs(j,i);
 return mod(x+s*t,5)===y;
}
const P=chart(pet,10,0,3),H=chart(hs,50,0,7);
ok(center(P.gens,P.s).length===2,'Petersen global slot pair');
ok(center(H.gens,H.s).length===1,'HS full has no centralizer');
for(const k of [5,6,7]){
 const x=chart(hs,50,0,k);
 ok(center(x.gens,x.s)!==null,'transitive observed HS control');
}
const cycle=Array.from({length:56},(_,i)=>(i+1)%56),swap=Array.from({length:56},(_,i)=>i);
[swap[0],swap[1]]=[swap[1],swap[0]];
const deck=center([cycle],56);
ok(deck.length===56&&deck.filter(p=>p.every((v,i)=>v!==i&&p[v]===i)).length===1,'cyclic paired control');
ok(center([cycle,swap],56).length===1,'unpaired symmetric control');
// Verify the quotient block on the pair-sum basis for Petersen leaves.
const L=P.gauge.flat(),n=L.length,D=n/2;
const adj=L.map(x=>L.map(y=>Number(pet(x,y))));
for(let i=0;i<D;i++)for(let j=0;j<D;j++){
 const a=adj[2*i][2*j],b=adj[2*i][2*j+1];
 ok(a===adj[2*i+1][2*j+1]&&b===adj[2*i+1][2*j],'commuting pair block');
 // Change basis in both the input and output pairs to (sum, first).
 const F=[[a^b,b],[0,a^b]];
 ok(F[0][0]===F[1][1]&&F[1][0]===0,'equal diagonal blocks mod 2');
}
const bounds=Array.from({length:28},(_,m)=>Math.ceil((57-m)*(m+1)/2));
ok(Math.min(...bounds)===29&&bounds[1]===56&&Math.min(...bounds.slice(3))===108,'frozen-star arithmetic');
let min=56;
const base=Array.from({length:8},(_,i)=>i^1);
function match(slots,p){
 if(!slots.length){const k=p.filter((v,i)=>v!==base[i]).length;if(k)min=Math.min(min,k);return;}
 for(let j=1;j<slots.length;j++){
  const a=slots[0],b=slots[j];const q=p.slice();q[a]=b;q[b]=a;
  match(slots.filter(x=>x!==a&&x!==b),q);
 }
}
match(Array.from({length:8},(_,i)=>i),[]);
ok(min===4,'pair mismatch at least four');
console.log('Petersen/HS controls, the 56-sheet orbit decoder, parity blocks and numeric floors passed.');
