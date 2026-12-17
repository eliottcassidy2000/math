// Run with node. All arithmetic in the determinant is exact.
import assert from 'node:assert/strict';
function det(m){m=m.map(r=>r.slice());let p=1n,s=1n,n=m.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&m[i][k]===0n)i++;if(i===n)return 0n;if(i!==k){[m[i],m[k]]=[m[k],m[i]];s=-s;}let d=m[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++)m[i][j]=(d*m[i][j]-m[i][k]*m[k][j])/p;m[i][k]=0n;}p=d;}return s*m[n-1][n-1];}
const F = Array.from({length:7},(_,i)=>[0,1,3].map(d=>[i,(i+d)%7])).flat();
const H = [];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
  const L = [[a,b],[a,c],[b,c]].map(([x,y])=>F.find(([i,l])=>i===x&&F.some(([j,m])=>j===y&&m===l))[1]);
  if(new Set(L).size<3) continue;
  H.push(F.map(([x,l])=>BigInt((x===a&&[L[0],L[1]].includes(l))||(x===b&&[L[0],L[2]].includes(l))||(x===c&&[L[1],L[2]].includes(l)))));
}
assert.equal(H.length,28);
assert.equal(det([1,2,3,4,5,6,8,9,10,12,14,15,16,17,18,21,22,23,24,26,27].map(i=>H[i])),-24576n);
const V=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>(1<<i)+(1<<(i+j+1)))).flat();
const E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
const P=[];
function walk(p){
 if(p.length===5){
  if(p[1]<p[4]&&!(V[p[0]]&V[p[4]])) P.push(E.map(([i,j])=>BigInt(p.some((v,k)=>v===i&&[p[(k+1)%5],p[(k+4)%5]].includes(j)))));
  return;
 }
 for(let j=p[0]+1;j<10;j++)if(!p.includes(j)&&!(V[j]&V[p.at(-1)]))walk([...p,j]);
}
for(let i=0;i<10;i++)walk([i]);
assert.equal(P.length,12);
assert.equal(det(P.slice(1).map(r=>[0,1,2,3,4,5,6,7,8,12,13].map(j=>r[j]))),32n);
console.log('Heawood and Petersen maximal minors verified.');