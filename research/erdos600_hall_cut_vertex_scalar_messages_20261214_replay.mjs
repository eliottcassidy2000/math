// node replay.mjs
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a); b=abs(b);while(b)[a,b]=[b,a%b];return a}
const Q=(a,b=1n)=>{a=BigInt(a); b=BigInt(b);if(b<0n){a=-a;b=-b}const d=gcd(a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);
const neg=([a,b])=>[-a,b], div=(a,[c,d])=>mul(a,Q(d,c)), ab=([a,b])=>[abs(a),b];
const lt=([a,b],[c,d])=>a*d<c*b, zero=Q(0),one=Q(1);
const sum=a=>a.reduce(add,zero); const min=a=>a.reduce((x,y)=>x==null||lt(y,x)?y:x,null);
function cost(E,U,x){return add(sum(x.map((v,i)=>mul(U[i],ab(v)))),
sum(E.map(([i,j,a,b])=>ab(add(mul(Q(a),x[i]),mul(Q(b),x[j]))))))}
function trees(n,E,root,forbidden=-1){
 const out=[];
 for(let m=1;m<(1<<n);m++){
  if((m>>root&1)==0||(forbidden>=0&&(m>>forbidden&1))) continue;
  const k=m.toString(2).replaceAll("0","").length, H=E.filter(([i,j])=>(m>>i&1)&&(m>>j&1));
  for(let u=0;u<(1<<H.length);u++){
   if(u.toString(2).replaceAll("0","").length!==k-1)continue;
   const x=Array(n).fill(null);x[root]=one;
   for(let t=0;t<k;t++)H.forEach(([i,j,a,b],e)=>{if(u>>e&1){
    if(x[i]&&!x[j])x[j]=mul(Q(-a,b),x[i]);
    if(x[j]&&!x[i])x[i]=mul(Q(-b,a),x[j]);
   }});
   if(x.filter(Boolean).length===k)out.push(x.map(v=>v||zero));
  }
 }
 return out;
}
function ratio(E,U,forbid=-1){
 return min(U.flatMap((_,i)=>i===forbid?[]:trees(U.length,E,i,forbid)
 .map(x=>div(cost(E,U,x),sum(x.map(ab))))));
}
let seed=827;const R=d=> (seed=(seed*48271)%2147483647)%d;
let checked=0,bad=0,negativeGamma=0;
for(let iter=0;iter<100;iter++){
 const shape=iter%2===0?[[0,1],[1,2],[2,0]]:[[0,1],[1,2],[2,3],[3,0]];
 const st=shape.length-1;
 const C=shape.map(([i,j])=>[i,j,1+R(7),1+R(7)]);
 const D=[[0,1],[1,2],[2,0]].map(([i,j])=>[i,j,1+R(7),1+R(7)]);
 const U=[zero,...Array.from({length:st},()=>Q(R(4)))];
 const V=Array.from({length:3},()=>Q(R(4)));
 const lift=E=>E.map(([i,j,a,b])=>[i?i+2:0,j?j+2:0,a,b]);
 const host=[...D,...lift(C)], un=[...V,...U.slice(1)];
 const opt=ratio(host,un);
 for(const trial of [Q(0),Q(1,2),Q(1),Q(3,2),Q(3),opt,add(opt,Q(1,101))]){
  const A=U.map((a,i)=>i?add(a,neg(trial)):a),B=V.map(a=>add(a,neg(trial)));
  let ans=lt(ratio(C,A,0),zero);
  if(ans)bad++;
  if(!ans){
   const gamma=min(trees(U.length,C,0).map(x=>cost(C,A,x)));
   if(lt(gamma,zero))negativeGamma++;
   const b=[add(B[0],gamma),...B.slice(1)];
   ans=lt(ratio(D,b),zero);
  }
  if(ans!==lt(opt,trial))throw Error("mismatch");
  checked++;
 }
}
console.log({checked,bad,negativeGamma});