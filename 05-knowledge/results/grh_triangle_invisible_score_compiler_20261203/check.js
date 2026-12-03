const assert=require("node:assert/strict");
const Theta=x=>x*(x*x-1n)/6n;
const eps=[[0,0],[1,0],[0,1],[1,1]];
function standard(n){return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>+(a<b)));}
function cube(a,b,c){
 const N=4*a+b+c+8,A=standard(N);
 function put(i,j){A[i][j]=1;A[j][i]=0;}
 const r0=4+2*a,x=a+4,flips=[];
 for(let i=0;i<4;i++)for(let j=4;j<N;j++)put(j,i);
 for(let z=0;z<a;z++)for(const [k,lose,gain] of [[4+z,1,0],[4+a+z,2,3]]){
   put(lose,k);put(k,gain);flips.push([lose,k],[k,gain]);
 }
 for(let i=0;i<4;i++){
   const [u,v]=eps[i], old=x+b*u+c*v+a*(u^v);
   const need=old-1-A[i].reduce((s,y)=>s+y,0);
   assert.ok(need>=0&&need<=N-r0);
   for(let j=r0;j<r0+need;j++)put(i,j);
 }
 const B=A.map(r=>r.slice());
 for(const [i,j] of flips){assert.equal(A[i][j],1);B[i][j]=0;B[j][i]=1;}
 return [A,B,[0,1,2,3]];
}
function join(blocks){
 const sizes=blocks.map(t=>t[0].length),n=sizes.reduce((s,x)=>s+x,0);
 const A=standard(n),B=standard(n),marks=[];let at=0;
 for(const [i,[U,V,M]] of blocks.entries()){
  for(let x=0;x<sizes[i];x++)for(let y=0;y<sizes[i];y++){
   A[at+x][at+y]=U[x][y];B[at+x][at+y]=V[x][y];
  }
  marks.push(...M.map(z=>at+z));at+=sizes[i];
 }
 return [A,B,marks];
}
function compile(q){
 const h=Math.abs(q);let L=1;while(L**3<=h)L++;
 const d2=Math.floor(h/(L*L)),d1=Math.floor(h/L)%L,d0=h%L;
 const [A,B,M]=join([cube(1,1,d0),cube(1,L,d1),cube(L,L,d2)]);
 return q<0?[B,A,M]:[A,B,M];
}
const index=(A,i)=>BigInt(1+A[i].reduce((s,z)=>s+z,0));
function moments(A,M){return [1n,2n].map(k=>M.reduce((s,i)=>s+index(A,i)**k,0n));}
const score=(A,M)=>M.reduce((s,i)=>s+Theta(index(A,i)),0n);
function triangles(A){let n=A.length,t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
 if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])t++;return t;}
for(let q=-150;q<=150;q++){
 const [A,B,M]=compile(q);
 assert.equal(score(B,M)-score(A,M),BigInt(q));
 assert.deepEqual(moments(A,M),moments(B,M));
 assert.equal(triangles(A),triangles(B));
}
const [A,B,M]=join([compile(5988),compile(-5987),compile(-7)]);
assert.equal(score(B,M)-score(A,M),-6n);
assert.equal(triangles(A),triangles(B));
console.log("Verified 301 signed gains and a joint ordinal sum");
