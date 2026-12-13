'use strict';
const assert=(a,m)=>{if(!a)throw Error(m)};
function field(q){
 const add=Array.from({length:q},(_,x)=>Array.from({length:q},(_,y)=>((x%3+y%3)%3)+(q===9?3*((Math.floor(x/3)+Math.floor(y/3))%3):0)));
 const mul=Array.from({length:q},(_,x)=>Array.from({length:q},(_,y)=>{
   const a=x%3,b=(x/3)|0,c=y%3,d=(y/3)|0;
   return ((a*c-b*d)%3+3)%3 + (q===9?3*((a*d+b*c)%3):0);
 }));
 const neg=add.map(a=>a.indexOf(0)), sq=mul.map((a,i)=>a[i]), mu=Array.from({length:q},(_,i)=>i).find(i=>i&&!sq.includes(i)), inv=mul[mu].indexOf(1);
 return {add,mul,neg,sq,mu,inv};
}
function verifyMap(q,r){
 const {add: A,mul:M,neg:D,sq:S,mu,inv}=field(q);
 const B=(a,b)=>A[a][D[b]], C=x=>M[x][S[x]];
 const f=([x,y,w])=>[A[A[D[M[C(x)][inv]]][M[x][S[y]]]][M[y][w]],A[A[D[M[mu][C(y)]]][M[S[x]][y]]][D[M[x][w]]],w];
 const V=Array.from({length:q**r},(_,j)=>Array.from({length:r},(_,i)=>Math.floor(j/q**i)%q));
 const Z=V.map(f);
 let zero=0,lf=Array(q).fill(0);
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  const [x,y]=V[i],[a,b,c]=V[i].slice(0,3).map((s,k)=>B(V[j][k],s));
  const lhs=[a,b,c].reduce((p,d,k)=>A[p][M[d][B(Z[j][k],Z[i][k])]],0);
  const u=B(B(M[a][y],M[b][x]),c), v=B(S[a],M[mu][S[b]]);
  const rhs=B(S[u],M[inv][S[v]]);
  assert(lhs===rhs,'complete square '+q);
  const same=!a&&!b&&!c;
  assert((lhs===0)===same,'zero direction '+q);
  if(same)zero++;lf[lhs]++;
 }
 assert(zero===V.length*(q**(r-3)-1)/2,'mask cost');
 console.log({field:q,rank:r,zeroPairs:zero,labelCounts:lf});
}
verifyMap(3,3);verifyMap(3,4);verifyMap(9,3);

const r=5,N=3**r;
const V=Array.from({length:N},(_,j)=>Array.from({length:r},(_,i)=>Math.floor(j/3**i)%3));
const P=V.slice(1).filter(x=>x.find(y=>y)!==2);
const dot=(x,y)=>x.reduce((t,a,i)=>t+a*y[i],0)%3;
const bits=P.map(x=>P.reduce((m,y,i)=>dot(x,y)===0?m|(1n<<BigInt(i)):m,0n));
const all=(1n<<BigInt(P.length))-1n;
let c4=0, low=0;
for(let a=0;a<P.length;a++)for(let b=a+1;b<P.length;b++)for(let c=b+1;c<P.length;c++){
 const hit=bits[a]|bits[b]|bits[c];if(hit===all)low++;
 for(let d=c+1;d<P.length;d++)if((hit|bits[d])===all)c4++;
}
assert(low===0&&c4===1210,'rank-five blocking count');
console.log({projectivePoints:P.length,smallestBlockingSize:4,optimalBlockingSets:c4});
