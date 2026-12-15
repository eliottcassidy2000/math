// node witt_nonsplit_fractional_root_replay_20261215.js
const zero=()=>[0n,0n,0n,0n];
const add=(a,b)=>a.map((x,j)=>x+b[j]), neg=a=>a.map(x=>-x), sub=(a,b)=>add(a,neg(b));
const c=x=>[BigInt(x),0n,0n,0n], w=[0n,1n,0n,0n], I=[-3n,-2n,-1n,0n];
// w^4+4w^3+10w^2+12w+10=0, I=i=-w^2-2w-3.
function pm(a,b){
  const t=Array(7).fill(0n);
  for(let j=0;j<4;j++)for(let k=0;k<4;k++)t[j+k]+=a[j]*b[k];
  for(let j=6;j>=4;j--)for(const [k,d] of [10n,12n,10n,4n].entries())t[j-4+k]-=t[j]*d;
  return t.slice(0,4);
}
function v2(x){if(x===0n)return Infinity;let r=0;while(x%2n===0n){x/=2n;r++}return r}
const val=a=>Math.min(...a.map((x,j)=>4*v2(x)+j));
function qm([a,b],[c,d]){
  const bd=pm(b,d);
  return[sub(pm(a,c),bd),sub(add(pm(a,d),pm(b,c)),bd)];
}
const qadd=([a,b],[c,d])=>[add(a,c),add(b,d)];
function calc(x){
  let [A,B]=x,u=x;
  for(let j=0;j<3;j++)u=qm(u,u);
  return [Math.min(val(sub(u[0],c(1))),val(u[1])),
          val(sub(add(sub(pm(A,A),pm(A,B)),pm(B,B)),I))];
}
let X=[[zero(),zero()]],p=c(1),R=[];
for(let k=1;k<=5;k++){
  X=X.flatMap(x=>[[zero(),zero()],[p,zero()],[zero(),p],[p,p]].map(d=>qadd(x,d)));
  p=pm(p,w);
  R.push(X.map(calc).filter(([a,b])=>Math.min(a,b)>=k).length);
}
const seeds=X.map(calc).filter(([a,b])=>b>=5);
// U_5 changes eighth powers only in U_17; the norm on U_5 is surjective.
for(let k=6;k<=17;k++)R.push(seeds.filter(([a])=>a>=k).length*2**(k-5));
const want="1,2,4,8,16,32,64,128,256,512,1024,2048,2048,4096,4096,0,0";
if(R.join()!==want)throw Error(R);
console.log(R);
