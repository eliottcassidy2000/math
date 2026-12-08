'use strict';
const check=(ok,msg)=>{if(!ok)throw Error(msg)};
const range=n=>Array.from({length:n},(_,i)=>i);
const mat=(n,f)=>range(n).map(i=>range(n).map(j=>f(i,j)));
const cyclic=(n,i,j,S)=>S.includes((j-i+n)%n);
const pal=[1,2,4], carousel=[1,2,3];
function board(S){return mat(49,(i,j)=>{
 if(i===j)return 0;
 return (i%7===j%7?cyclic(7,Math.floor(i/7),Math.floor(j/7),pal):cyclic(7,i%7,j%7,S))?1:-1;
})}
const A=board(pal), B=board(carousel);
function fourth(S){return range(S.length).reduce((t,i)=>t+range(S.length).reduce((u,j)=>u+S[i].reduce((v,x,k)=>v+x*S[k][j],0)**2,0),0)}
check(fourth(A)===707952&&fourth(B)===1783600,'fourth traces');
for(let i=0;i<49;i++)for(let a=0;a<7;a++){
 const F=range(7).map(k=>A[i][a+7*k]-B[i][a+7*k]);
 check(F.every(x=>x===F[0]),'difference constant on each coset');
}
const HS=mat(50,(s,t)=>{
 if(s>=25&&t<25)[s,t]=[t,s];
 const i=Math.floor(s/5)%5,j=Math.floor(t/5)%5,x=s%5,y=t%5;
 return +(s<25&&t>=25?(y-x-i*j+25)%5===0:i===j&&(s<25?[1,4]:[2,3]).includes((5+y-x)%5));
});
const pairs=[];for(let x=0;x<5;x++)for(let y=x+1;y<5;y++)pairs.push((1<<x)|(1<<y));
const Petersen=mat(10,(i,j)=>+!(pairs[i]&pairs[j]));
function* perms(array){if(!array.length)yield [];else for(const x of array)for(const p of perms(array.filter(y=>y!==x)))yield [x,...p]}
function test(G,d,expected){
 const n=G.length;check(n===d*d+1,'order');
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   check(G[i][j]===G[j][i],'symmetric');
   check(G[i].reduce((s,x,k)=>s+x*G[k][j],0)+G[i][j]===(i===j?d:1),'Moore relation');
 }
 for(let r=0;r<n;r++){
  const centers=range(n).filter(i=>G[r][i]);
  const L=centers.map(i=>range(n).filter(j=>j!==r&&G[i][j]));
  const P=centers.map((_,i)=>centers.map((_,j)=>L[i].map(x=>L[j].findIndex(y=>G[x][y]))));
  for(const i of range(d))for(const j of range(d))if(i!==j){
   check(new Set(P[i][j]).size===d-1&&!P[i][j].includes(-1),'matching');
   for(const x of range(d-1)){
    const y=[P[i][j][x],...range(d).filter(k=>k!==i&&k!==j).map(k=>P[k][j][P[i][k][x]])];
    check(new Set(y).size===d-1,'direct and two-contact fan');
   }
  }
  const M=[];for(let i=1;i<d;i++)for(let j=1;j<d;j++)if(i!==j)
   M.push(range(d-1).map(x=>P[j][0][P[i][j][P[0][i][x]]]));
  let count=0;for(const p of perms(range(d-1)))if(M.every(g=>g.every((v,x)=>p[v]===g[p[x]])))count++;
  check(count===expected,'centralizer');
 }
 console.log('all roots: degree',d,'common transport centralizer',expected);
}
test(Petersen,3,2);
test(HS,7,1);
console.log('49-board fourth traces',fourth(A),fourth(B));
