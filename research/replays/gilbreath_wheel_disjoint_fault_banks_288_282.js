const C0=1294268779,l=1294262657,r=1294271569;
const P=[];for(let x=l;x<=r;x+=2){
 let ok=true;for(let p=3;p*p<=x;p+=2)if(x%p===0){ok=false;break;}if(ok)P.push(x);
}
if(P.length!==413 || P[264]!==C0)throw Error("fixture");
const P2=[],a=436273291;
for(let x=a-12000;x<=a+12000;x+=2){let ok=true;for(let p=3;p*p<=x;p+=2)if(x%p===0){ok=false;break;}if(ok)P2.push(x);}
const k=P2.indexOf(a);
const tables=[[[1,[3]],[3,[7]],[3,[3,5]],[4,[3,7]],[38,[5]],[41,[3]],[44,[7]],[46,[3,5]],[106,[3]],[107,[5,7]],[127,[3]],[129,[3]],[197,[3,5]],[198,[3]],[199,[3,5]],[200,[3]],[208,[3]],[209,[3]],[262,[3]],[262,[5]],[263,[5]],[263,[3]],[264,[7]],[264,[5]],[264,[3]],[266,[3,5,7]],[364,[3]],[365,[3,7]],[366,[3]],[367,[3]],[367,[5]]],[[2,[3]]],[[22,[3,5]],[23,[3]],[24,[5]],[24,[3]],[25,[3,5]],[29,[5]],[35,[5]],[36,[3]],[37,[3]],[37,[5]],[38,[3]],[39,[3]],[40,[3,5]],[41,[5]],[41,[3]],[42,[5]],[42,[3]],[44,[3]],[55,[3,5]],[56,[3]],[81,[5]],[82,[3,5]],[104,[3]],[108,[3]],[124,[5]],[125,[3,5]],[154,[3]],[156,[3]],[156,[5]],[160,[3]],[173,[3,5]],[174,[3]],[177,[3]],[178,[3,5]],[191,[3]],[192,[5]],[202,[3]],[205,[3]],[208,[3]],[210,[5]],[219,[3]],[221,[3]],[229,[3]],[231,[3,5]]]];
function verify(T,M,Q,W){
 const J=T.length-1,r=[T[0]];
 for(let i=1;i<=J;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[J]-r[J])/M,I=K+1;
 const B=Array.from({length:J},(_,i)=>Array.from({length:K+1},(_,k)=>
    Q.reduce((s,p,j)=>s|(((r[i]+M*k)%p===0?1:0)<<j),0)));
 const G=Array.from({length:J},()=>[]), types={};
 for(const [i,P] of W){
  const m=P.reduce((n,p)=>n|(1<<Q.indexOf(p)),0);
  if(G[i].some(b=>b&m))throw Error("overlap");G[i].push(m);
  types[P.length]=(types[P.length]||0)+1;
  let g=0;
  for(let j=1;j<J;j++) {g=B[j].findIndex((u,k)=>k>=g&&u===(i===j?m:0));if(g<0)throw Error("missing witness");}
 }
 let good=0,bad=I;
 for(let i=1;i<J;i++){
  let b=I;
  for(let k=0;k<=K;k++)if(!G[i].some(m=>(B[i][k]&m)===m)&&(k>=bad||(k>=good&&B[i][k]))){b=k;break;}
  good=B[i].findIndex((m,k)=>k>=good&&!m);if(good<0)throw Error("genuine path missing");bad=b;
 }
 if(bad!==I)throw Error("uncovered bad path");
 return {n:W.length,types};
}
const R=[[P,68,[3,5,7]],[P2.slice(k-22,k),52,[3,5]],[P2.slice(k,k+247),52,[3,5]]].map(([T,M,Q],i)=>verify(T,M,Q,tables[i]));
if(JSON.stringify(R)!==JSON.stringify([{n:31,types:{1:23,2:7,3:1}},{n:1,types:{1:1}},{n:44,types:{1:35,2:9}}]))throw Error(JSON.stringify(R));
console.log(R);
