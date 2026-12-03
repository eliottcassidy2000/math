const assert=require("node:assert/strict");
function standard(n){return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>+(a<b)));}
function bank(B){
 const G=4*(B-1),M=4*G,C=2*B+3,n=M+B+C,A=standard(n);
 function set(A,v,w){A[v][w]=1;A[w][v]=0;}
 const moves=[];
 for(let i=0;i<G;i++){
  const [s,r,t]=[[1,1,1],[B,1,1],[B,B,1],[B,B,B]][Math.floor(i/(B-1))];
  const F=[];
  for(let k=0;k<4;k++){
   const v=4*i+k;
   for(let j=0;j<B;j++){
    if(j<s&&k>=2)set(A,v,M+j);else set(A,M+j,v);
    if(j<s)F.push([v,M+j]);
   }
   const w=[0,1+r+t,2+r,3+t][k];
   for(let j=0;j<C;j++)if(j<w)set(A,v,M+B+j);else set(A,M+B+j,v);
  }
  moves.push(F);
 }
 function state(q){
   const D=A.map(r=>r.slice());
   for(let j=0;j<4;j++){
    const digit=Math.floor(q/(B**j))%B;
    for(let k=0;k<digit;k++)for(const [x,y] of moves[j*(B-1)+k]){
     D[x][y]^=1;D[y][x]^=1;
    }
   }
   return D;
 }
 return state;
}
const degrees=A=>A.map(r=>r.reduce((s,z)=>s+z,0));
const theta=d=>BigInt(d)*(BigInt(d)+1n)*(BigInt(d)+2n)/6n;
const score=A=>degrees(A).reduce((s,d)=>s+theta(d),0n);
function census(A){
 const out=[0,0,0,0];let tri=0;
 for(let a=0;a<A.length;a++)for(let b=a+1;b<A.length;b++)for(let c=b+1;c<A.length;c++){
  if(A[a][b]===A[b][c]&&A[b][c]===A[c][a])tri++;
  for(let d=c+1;d<A.length;d++){
   const S=[a,b,c,d], ds=S.map(v=>S.reduce((s,w)=>s+A[v][w],0));
   const top=ds.includes(3),bottom=ds.includes(0);
   out[top&&bottom?0:top?1:bottom?2:3]++;
  }
 }
 return [tri,out];
}
const S=bank(4),A=S(0),base=score(A),ds=degrees(A);
const moment=D=>D.reduce((s,d)=>s+d*(d-1)/2,0);
const before=census(A);
for(let q=0;q<256;q++){const B=S(q);assert.equal(score(B)-base,BigInt(q));assert.equal(moment(degrees(B)),moment(ds));}
const after=census(S(255));
assert.equal(before[0],5472);assert.equal(after[0],5472);
assert.equal((after[1][1]-after[1][2])-(before[1][1]-before[1][2]),510);
function bin(n,k){let v=1n;if(n<k)return 0n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
function productCoeff(outer,inner,k){
 const m=inner.length,u=degrees(outer),v=degrees(inner);
 return u.reduce((s,d)=>s+v.reduce((t,e)=>t+bin(m*d+e,k),0n),0n);
}
const W=bank(2),m=W(0).length;
for(let k=0;k<=6;k++){
 const diff=productCoeff(W(2),W(3),k)-productCoeff(W(0),W(3),k)-productCoeff(W(2),W(0),k)+productCoeff(W(0),W(0),k);
 assert.equal(diff,k===6?6n*BigInt(m)**3n:0n);
}
console.log({B:4,vertices:A.length,gains:256,triangles:before[0],score:String(base),productOrder:m*m,normalizedProduct:6});
