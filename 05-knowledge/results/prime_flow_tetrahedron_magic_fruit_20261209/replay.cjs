'use strict';
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const R=n=>Array.from({length:n},(_,i)=>i), pairs=n=>R(n).flatMap(i=>R(i).map(j=>[j,i]));
const perms=a=>a.length?a.flatMap(x=>perms(a.filter(y=>x!==y)).map(p=>[x,...p])):[[]];
const A=n=>R(n).map(()=>R(n).map(()=>0));
const upd=(a,i,j)=>{a[i][j]++;a[j][i]--;};
const bound=2000000,D=[1,3,7,9],primes=new Uint8Array(bound+1);
primes.fill(1,2);for(let p=2;p*p<=bound;p++)if(primes[p])for(let k=p*p;k<=bound;k+=p)primes[k]=0;
const J=A(4),w=[];let f=-1,k=-1,lastTie=0,firstFull=0,c37=0;const orders=new Set();
for(let n=3;n<=bound;n++)if(primes[n]&&D.includes(n%10)){
 const j=D.indexOf(n%10);
 if(f===-1)f=j;else{
  upd(J,k,j);upd(J,f,k);upd(J,j,f);
  if(n-w[w.length-1]<=8)c37+=(k===1&&j===2?1:k===2&&j===1?-1:0);
 }
 w.push(n);k=j;
 const s=pairs(4).map(([i,j])=>Math.sign(J[i][j]));
 if(s.includes(0))lastTie=n;else{if(!firstFull)firstFull=n;orders.add(s.join());}
}
eq(w.length,148931);eq(firstFull,61);eq(lastTie,1901);eq(orders.size,2);
eq(J,[[0,3436,2629,-6065],[-3436,0,747,2689],[-2629,-747,0,3376],[6065,-2689,-3376,0]]);
eq(c37,-2498);eq(J[1][2]-c37,3245);
const phi=[0,-J[2][3],J[1][3],-J[1][2]];eq(phi,[0,-3376,2689,-747]);
const ord=phi.slice().sort((a,b)=>a-b);
eq(ord.slice(1).map((a,i)=>a-ord[i]),[2629,747,2689]);
const opp=[[J[0][1],J[2][3]],[J[0][2],J[1][3]],[J[0][3],J[1][2]]].map(P=>P.reduce((s,x)=>s+x*x,0)).sort((x,y)=>x-y);
eq(opp,[14142362,23203472,37342234]);
const H=[], margins=[];
for(let k=0;k<4;k++){
 const a=x=>{let d=D.indexOf(x%10);return d===k&&x%20>=10?4:d;};
 const F=A(5);for(let j=0;j<w.length;j++)upd(F,a(w[j]),a(w[(j+1)%w.length]));
 H.push(perms(R(5)).filter(q=>q.slice(1).every((x,i)=>F[q[i]][x]>0)).length);
 margins.push(Math.min(...pairs(5).map(([i,j])=>Math.abs(F[i][j]))));
}
eq(H,[11,9,9,11]);eq(margins,[102,20,2,39]);
for(const [p,u,v] of [[5,4,[3,3,3,3]],[7,5,[5,3,1,1]]]){
 eq(R(4).map(j=>R(p).filter(x=>{for(let k=0;k<=j;k++){if(x===1||x===p-1)return false;x=x*u%p;}return true;}).length),v);
}
const G=R(12), d=x=>[Math.floor(x/4),(x>>1)&1,x&1], nm=x=>Math.min(x,11-x);
let ports=new Map, edges=0;
for(const x of G)for(const y of G)if(x<y&&d(x).reduce((s,z,i)=>s+Math.abs(z-d(y)[i]),0)===1){
 edges++;
 const k=[nm(x),nm(y)].sort((a,b)=>a-b).join(',');ports.set(k,(ports.get(k)||0)+1);
}
eq(edges,20);eq(ports.size,9);eq(ports.get('4,5'),4);eq([...ports].reduce((s,[k,v])=>s+v/2,0),10);
console.log('Prime-window walls, five-label refinements, and folded divisor-stock ghost verified.');
