'use strict';
const ck=(x,m)=>{if(!x)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m);
const R=n=>Array.from({length:n},(_,i)=>i),mod=(x,m)=>(x%m+m)%m, perms=S=>S.length?S.flatMap(x=>perms(S.filter(y=>y!==x)).map(w=>[x,...w])):[[]];
const pairs=R(4).flatMap(a=>R(4).filter(b=>a<b).map(b=>[a,b]));
function sign(k,a,b){return a<b?(k>>pairs.findIndex(([u,v])=>u===a&&v===b)&1):1-sign(k,b,a);}
function signedOrbits(p){const seen=new Set(), o=[];
 for(const [i,j] of pairs){const key=(a,b)=>4*Math.min(a,b)+Math.max(a,b);if(seen.has(key(i,j)))continue;
 let a=i,b=j,L=0;do{seen.add(key(a,b));[a,b]=[p[a],p[b]];L++;}while(key(a,b)!==key(i,j));o.push([L,a===i?0:1]);}
 return o;
}
for(const p of perms(R(4))){
 let hist=Array(7).fill(0);for(let k=0;k<64;k++)hist[pairs.filter(([a,b])=>sign(k,a,b)!==sign(k,p[a],p[b])).length]++;
 let g=[1];for(const [L,e] of signedOrbits(p)){
  const choose=(n,k)=>k===0?1:n*choose(n-1,k-1)/k;
  const h=Array(g.length+L).fill(0);for(let i=0;i<g.length;i++)for(let j=e;j<=L;j+=2)h[i+j]+=2*g[i]*choose(L,j);g=h;
 }g.push(...Array(7-g.length).fill(0));eq(hist,g,'defect polynomial');
}
const G=perms(R(4)).filter(p=>p[0]===0),base=R(4),images=new Set(G.map(p=>p.join()));
eq(perms(R(4)).filter(pi=>G.every(g=>images.has(g.map(i=>pi[i]).join()))).map(p=>p.join()),G.map(p=>p.join()),'packet stabilizer');
for(const q of [3,7,11]){
 const L=R(q).map(i=>[i,1]).concat([[1,0]]),det=([a,b],[c,d])=>mod(a*d-b*c,q),sq=new Set(R(q-1).map(i=>mod((i+1)**2,q))), chi=x=>sq.has(x)?1:-1;
 const triple=(a,b,c)=>chi(det(a,b))*chi(det(b,c))*chi(det(c,a));
 for(const M of [[[1,1],[0,1]],[[1,0],[0,2]],[[0,1],[1,0]]]){
  const v=([x,y])=>M.map(([a,b])=>mod(a*x+b*y,q));
  const canon=x=>L.find(y=>det(x,y)===0);
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++){
   const l=[L[i],L[j],L[k]];eq(triple(...l.map(x=>canon(v(x)))),chi(det(...M))*triple(...l),'projective determinant sign');
  }
 }
}
console.log('Edge-orbit defect enumerators, packet stabilizer, and torsion switching covariance pass.');