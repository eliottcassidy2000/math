// Ferrers carry and physical square-sum switch replay. Run with Node.
const check=(b,m)=>{if(!b)throw Error(m)};
const alpha=(3-Math.sqrt(5))/2;
const frac=x=>((x%1)+1)%1;
function boundaries(q){return Array.from({length:q},(_,j)=>frac(-j*alpha)).sort((a,b)=>a-b);}
function rank(x,c){x=frac(x);let j=0;while(j+1<c.length&&c[j+1]<x)j++;return j;}
const C=boundaries(8), D=8*alpha-3;
for(const [p,q] of [[1,3],[2,5],[3,8],[5,13],[8,21],[13,34],[21,55],[34,89],[55,144],[89,233]]){
 const c=boundaries(q),d=q*alpha-p, cuts=[...c,frac(-q*alpha),1].sort((a,b)=>a-b);
 for(let j=0;j+1<cuts.length;j++){
  const x=(cuts[j]+cuts[j+1])/2, i=rank(x,c), actual=rank(x+alpha,c);
  const active=d>0?x>1-d:x< -d;
  check(actual===((i+p+(active?Math.sign(d):0))%q+q)%q,"Ferrers transition "+q);
 }
}
for(let i=1;i<500;i++){
 const u=(i/500)*D;let t=1;for(;t<=21;t++)if(frac(1-u+t*alpha)>1-D)break;
 check(t===(u<((1+Math.sqrt(5))/2)**(-8)?13:21),"first carry return");
}
function comp(N){
 let v=[8,9,13,...Array.from({length:N-15},(_,i)=>i+16)],seen=new Set([9]),q=[9];
 for(let i=0;i<q.length;i++)for(const x of v)if(!seen.has(x)&&Number.isInteger(Math.sqrt(x+q[i]))){seen.add(x);q.push(x);}
 return q.sort((a,b)=>a-b);
}
check(comp(40).join()==="9,16,18,20,22,24,25,27,29,31,33,35,37,39,40","pre-cutoff component");
check([8,13].every(x=>comp(41).includes(x)),"two exits at 41");
for(const [C0,A0] of [[9n,7n],[15n,11n]]){
 let C=C0,A=A0;
 for(let j=0;j<20;j++){
  const B=(A*A-25n)/4n, X=A*A-8n,Y=A*A-9n,Z=B*B-13n;
  check((new Set([X,Y,Z])).size===3&&Z>15n&&9n+Y===A*A&&X+Y===C*C&&X+8n===A*A&&X+Z===(B+2n)**2n&&Z+13n===B*B,"Pell fork");
  [C,A]=[3n*C+4n*A,2n*C+3n*A];
 }
}
console.log("Ferrers cut, 13/21 return, cutoff 41, and both Pell forks verified");
