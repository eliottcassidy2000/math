'use strict';
const G=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){const m=Array.from({length:8},(_,i)=>((i&1)?a:0)^((i&2)?b:0)^((i&4)?c:0));if(new Set(m).size===8)G.push(m);}
const I=[0,1,2,3,4,5,6,7],comp=(a,b)=>b.map(x=>a[x]),inv=a=>I.map(x=>a.indexOf(x)),apart=(a,b)=>a.slice(1).every((v,i)=>v!==b[i+1]);
const Singer=G.filter(a=>apart(a,I));
const mul=(a,b)=>{let z=0;for(let i=0;i<3;i++){if(b>>i&1)z^=a;a<<=1;if(a&8)a^=11;}return z;};
const P=Array.from({length:8},(_,x)=>I.map(y=>[0,1,1,0,1,0,0,1][x&y]));
function blocks(A,B,C,D){
 for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++){
   let seen=0;for(const [a,b] of [[I,I],[A,B],[C,D]])for(let x=0;x<8;x++)seen|=1<<(P[u][x]|P[v][a[x]]<<1|P[w][b[x]]<<2);
   if(seen!==255)return false;
 }return true;
}
const rows=[];
for(const a0 of [2,3]){
 const A=I.map(x=>mul(a0,x)),ai=inv(A);let tested=0,passed=[];
 for(const B of Singer)if(apart(B,A)){
  const z=comp(B,ai);
  for(const C of Singer)if(apart(C,A)){
   const ci=inv(C);
   for(const D of Singer)if(apart(D,B)&&apart(comp(D,ci),z)){
    tested++;if(!blocks(A,B,C,D))continue;
    for(const L of [B,C,D])if(String(comp(L,A))!==String(comp(A,L)))throw Error("non-field star");
    passed.push([a0,B[1],C[1],D[1]]);
   }
  }
 }
 if(tested!==616||passed.length!==2)throw Error("table");
 rows.push({a0,tested,passed});
}
if(G.length!==168||Singer.length!==48)throw Error("groups");
console.log(JSON.stringify(rows));

