'use strict';
const R=n=>Array.from({length:n},(_,i)=>i), m=(x,p)=>(x%p+p)%p;
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const assert=(x,s)=>{if(!x)throw Error(s);};
const coeff=[[2,3,1,6],[0,0,1,1],[1,0,2,3],[2,-5,5,2],[2,-9,9,2]];
const f=([a,b,c,d],n)=>(a*n+b*n*n+c*n**3)/d;
const T=n=>coeff[0]&&f(coeff[0],n);
const shifts=[[1,0,0],[1,4,1],[1,2,1],[1,8,6],[1,16,10]];
for(let n=-10;n<11;n++)for(let j=0;j<5;j++)eq(f(coeff[j],n),shifts[j].reduce((s,a,i)=>s+a*T(n-i),0));
const sumset=(A,B,q)=>new Set([...A].flatMap(a=>[...B].map(b=>m(a+b,q))));
for(const p of [5,7,11,13,19,31,47,71]){
 const H=coeff.map(([a,b,c,d])=>R(p).map(x=>[m((a*x+b*x*x+c*x**3)*R(p).find(y=>m(y*d,p)===1),p),m(a+2*b*x+3*c*x*x,p)!==0]));
 for(let i=0;i<5;i++)for(let j=i;j<5;j++){
  let A=new Set();for(const [a,u] of H[i])for(const [b,v] of H[j])if(u||v)A.add(m(a+b,p));
  if(i===1&&j===1&&p===7)eq([...A].sort((x,y)=>x-y),[0,1,2,5,6]);else eq(A.size,p);
 }
}
const Q=[2,8,16,3,9,27,81,25,49,77,225,945];
for(const q of Q){
 const rows=coeff.map(c=>new Set(R(6*q).map(n=>m(f(c,n),q))));
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)eq(sumset(rows[i],rows[j],q).size,q);
 if(q===9){let a=new Set([0]);for(let i=0;i<3;i++)a=sumset(a,rows[1],q);eq(a.size,7);eq(sumset(a,rows[1],q).size,9);}
}
const pair=R(4).flatMap(i=>R(i).map(j=>[j,i]));
const p4=a=>a.length===0?[[]]:a.flatMap(x=>p4(a.filter(y=>y!==x)).map(p=>[x,...p]));
const seen=new Map(),inc=k=>seen.set(k,(seen.get(k)??0)+1);
for(let mask=0;mask<64;mask++){
 const edge=(i,j)=>{if(i===j)return false;if(i>j)return !edge(j,i);return !!(mask>>pair.findIndex(([a,b])=>a===i&&b===j)&1);};
 const deg=R(4).map(i=>R(4).filter(j=>edge(i,j)).length);
 const strong=Math.max(...deg)===2&&Math.min(...deg)===1;
 if(strong){
  const central=R(4).flatMap(i=>R(4).filter(j=>deg[i]===1&&deg[j]===2&&edge(i,j)).map(j=>[i,j]));
  eq(central.length,1);
 }
 const hp=p4(R(4)).filter(P=>P.slice(1).every((x,k)=>edge(P[k],x))).length;
 eq(hp,strong?5:Math.min(...deg)===0&&Math.max(...deg)===3?1:3);
 if(strong)inc('fix');
 else for(const d of [0,3])if(deg.includes(d))inc(hp+':'+d);
}
eq([...seen.entries()].sort(),[['1:0',24],['1:3',24],['3:0',8],['3:3',8],['fix',24]]);
// Exact coefficients in Z[phi], phi^2=1+phi.
const add=([a,b],[c,d])=>[a+c,b+d], neg=([a,b])=>[-a,-b], mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const dot=(A,B)=>A.map((x,i)=>mul(x,B[i])).reduce(add,[0,0]);
const rot=([a,b,c],i)=>[a,b,c].slice(i).concat([a,b,c].slice(0,i));
const pm=[1,-1], I=[1,0], phi=[0,1], a=[-1,1], zero=[0,0];
const sign=(x,s)=>s===1?x:neg(x);
const cube=pm.flatMap(x=>pm.flatMap(y=>pm.map(z=>[[x,0],[y,0],[z,0]])));
const D=cube.concat(R(3).flatMap(i=>pm.flatMap(x=>pm.map(y=>rot([zero,sign(a,x),sign(phi,y)],i)))));
const F=R(3).flatMap(i=>pm.flatMap(x=>pm.map(y=>rot([zero,sign(phi,x),sign(I,y)],i))));
const cmp0=([a,b])=>{const A=2*a+b;if(!b)return Math.sign(A);if(A*b>=0)return Math.sign(b);return Math.sign(A)*Math.sign(A*A-5*b*b);};
const near=(v,w)=>v!==w&&JSON.stringify(dot(v,w))==='[-1,2]';
const facets=F.map(n=>D.filter(v=>JSON.stringify(dot(n,v))==='[1,1]'));
for(let i of D){eq(dot(i,i),[3,0]);eq(D.filter(j=>near(i,j)).length,3);}
for(let i of F)assert(D.every(v=>cmp0(add(dot(i,v),[-1,-1]))<=0),'supporting face');
for(let A of facets){eq(A.length,5);for(let v of A)eq(A.filter(w=>near(v,w)).length,2);}
for(let i of D)for(let j of D)if(near(i,j))eq(facets.filter(A=>A.includes(i)&&A.includes(j)).length,2);
// Ogg primes: rational Legendre parameters and the two 3-torsion actions.
const primes=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71];
const g=(x,y)=>y?g(y,x%y):x;
eq(primes.filter(p=>((p-1)/g(12,p-1))%3===0),[19]);
const n3=[],l2=[];
for(const p of primes.filter(p=>p>3)){
 const points=R(3).map(x=>[1,x]).concat([[0,1]]);
 const mat=([x,y])=>[m(-p*y,3),x];
 const fix=points.filter(([x,y])=>{let [u,v]=mat([x,y]);return m(x*v-y*u,3)===0;});
 eq(fix.length,p%3===2?2:0);n3.push(fix.length);
 const N=(p-1)/2, f=[1], iv=x=>R(p).find(a=>a*x%p===1);
 for(let i=1;i<=N;i++)f.push(f[i-1]*(N+1-i)*iv(i)%p);
 l2.push(R(p).filter(t=>t>1&&!f.reduceRight((a,b)=>m(a*t+b*b,p),0)).length);
}
eq(l2,[0,3,3,0,0,3,9,0,9,0,15,9,21]);
console.log('Five tournament states; golden cube completion; local residue data and Ogg torsion checked.');
