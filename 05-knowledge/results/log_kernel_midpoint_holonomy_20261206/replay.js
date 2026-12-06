'use strict';
const assert=(p,s)=>{if(!p)throw Error(s);};
const check=(a,b)=>assert(Math.abs(a-b)<1e-9,'expected '+b+' received '+a);
const k=.5,a=x=>k/Math.tanh(k*x),b=x=>k/Math.sinh(k*x);
function reduce(Q,v){
 const q=Q[v][v];
 return Q.filter((_,i)=>i!==v).map((row,i)=>row.filter((_,j)=>j!==v).map((x,j)=>{
  const i0=i+(i>=v),j0=j+(j>=v);return x-Q[i0][v]*Q[v][j0]/q;
 }));
}
function network(n,E){
 const Q=Array.from({length:n},()=>Array(n).fill(0));
 for(const [i,j,l,s] of E){Q[i][i]+=a(l);Q[j][j]+=a(l);Q[i][j]-=s*b(l);Q[j][i]-=s*b(l);}
 return Q;
}
const length=.75, edges=[[0,1,length,1],[1,3,length,1],[0,2,length,1],[2,3,length,1]];
const diamond=(sign)=>reduce(reduce(network(4,edges.map((e,i)=>[...e.slice(0,3),i===3?sign:1])),2),1);
check(diamond(1)[0][1],-2*b(2*length));check(diamond(-1)[0][1],0);
const mid=network(8,edges.map(([i,j,l,s],q)=>[i,4+q,l/2,1]).concat(edges.map(([i,j,l,s],q)=>[4+q,j,l/2,q===3?-1:s])));
let R=mid;for(let i=3;i>=0;i--)R=reduce(R,i);
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 const adjacent=edges[i].slice(0,2).some(v=>edges[j].slice(0,2).includes(v));
 assert((Math.abs(R[i][j])>1e-10)===adjacent,'midpoint line graph');
}
assert([-R[0][1],-R[1][3],-R[3][2],-R[2][0]].reduce((x,y)=>x*Math.sign(y),1)===-1,'holonomy');
const r=Math.exp(-.25);
assert((1+r*r)*(1+2*r*r)-6*r*r<0,'K23 geodesic Gram counterexample');
function gcd(a,b){return b?gcd(b,a%b):a;}
const H={};for(let n=0;n<140;n++)if(gcd(n,140)===1){
 const key=[n%4===1?1:-1,[1,4].includes(n%5)?1:-1,[1,2,4].includes(n%7)?1:-1].join(',');
 H[key]=(H[key]||0)+1;
}
assert(Object.keys(H).length===8&&Object.values(H).every(n=>n===6),'eight CRT fields');
console.log('Metric edge gluing, signed midpoint recovery, and eight arithmetic sheets verified.');
