"use strict";
const assert=(ok,m)=>{if(!ok)throw Error(m);};
const Q=256, X=Array.from({length:Q},(_,i)=>i);
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>>=1;a<<=1;if(a&256)a^=0x11b;}return c;}
const T=X.map(x=>Uint16Array.from(X,y=>mul(x,y)));
const F=Array.from({length:8},(_,j)=>Uint16Array.from(X,x=>{for(let k=0;k<j;k++)x=T[x][x];return x;}));
for(const a of X)assert(T[a].includes(1)||!a,"field");
const W=new Uint16Array(9);
function check(i,a,b,c,gen){
 // Right skew division of Z^8-1 by Z^4+aZ^i+bZ+c in characteristic two.
 W.fill(0);W[0]=W[8]=1;
 for(let k=8;k>=4;k--){
  const lead=W[k];if(!lead)continue;
  const h=k-4,U=F[(h*gen)%8],l=T[lead];
  W[k]=0;W[h+i]^=l[U[a]];W[h+1]^=l[U[b]];W[h]^=l[U[c]];
 }
 return !(W[0]|W[1]|W[2]|W[3]);
}
let mono=0,mixed=0,mono2=0,mixed2=0,mono3=0,mixed3=0;
for(const a of X)for(const b of X){
 const p1=(T[F[4][a]][F[2][b]]^T[F[4][b]][F[1][a]])===0;
 const p3=(T[F[4][a]][F[6][b]]^T[F[4][b]][F[3][a]])===0;
 const top=F[4][b]^T[T[F[4][a]][F[3][a]]][F[2][a]];
 for(let c=1;c<Q;c++){
  if(p1&&check(2,a,b,c,1)){mono++;mixed+=!!b;}
  if(p3&&check(2,a,b,c,3)){mono2++;mixed2+=!!b;}
  if(T[T[top][c]][F[1][c]]===b&&check(3,a,b,c,1)){mono3++;mixed3+=!!b;}
 }
}
assert(mono===867&&mixed===510&&mono2===mono&&mixed2===mixed,"consecutive-prefix kernel count");
assert(mono3===1037&&mixed3===1020,"split support kernel count");
function gb(n,j){let a=1n,b=1n;for(let i=0;i<j;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(j-i)-1n;}return a/b;}
let C=0n;
for(let j=0;j<=8;j++)C+=gb(8,j)*(j%2?-1n:1n)*2n**BigInt(j*(j-1)/2)*256n**BigInt(Math.max(4-j,0));
console.log(JSON.stringify({monic:[mono,mono2,mono3],mixed:[mixed,mixed2,mixed3],C4:String(C),
 prefix:String(C+64n*255n*BigInt(mono)),split:String(C+64n*255n*BigInt(mono3))}));
