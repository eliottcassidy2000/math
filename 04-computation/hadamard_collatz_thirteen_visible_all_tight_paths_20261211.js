function test(d,s,q,p,horizon){
const m=3**d,n=2*m/3,L=3*n,pos=new Int32Array(m),o=new Int32Array(L).fill(-1),r=new Int32Array(n);
let x=1;for(let i=0;i<n;i++){x=(x+(x%2)*m)/2;pos[x]=i;r[i]=x;}
x=1;for(let k=0;k<L;k++){if(x%9===4||x%9===7)o[k]=pos[(x-1)/3];x=(x+(x%2)*3*m)/2;}
const visits=(a,c,fn)=>{let lo=Infinity,hi=-Infinity;for(const x of a){lo=Math.min(lo,x);hi=Math.max(hi,x);}
let z=1e8;for(let k=-(Math.floor((hi-lo)/c)+4);k<L;k++){const j=o[(k+L)%L];const delta=j<0?1e8:a[j];fn(k,j,z,delta);z=Math.min(z,delta)+c;}};
function step(a,c){let b=new Int32Array(n).fill(-1e8);
visits(a,c,(k,j,z,delta)=>{if(k>=0)b[k%n]=Math.max(b[k%n],Math.min(z,delta)+c);});return b;}
let V=new Int32Array(n),P=new Int32Array(n).fill(-1e8),W;
for(let h=0;h<=s+q;h++){if(h===s)W=V.slice();if(h===s+q){if(!V.every((v,i)=>v===W[i]+p))throw Error('period');break;}if(h>=s)for(let i=0;i<n;i++)P[i]=Math.max(P[i],q*V[i]-(h-s)*p);V=step(V,1);}
let it=0;while(true){const B=step(P,q).map(x=>x-p);if(B.every((v,i)=>v===P[i]))break;P=B;if(++it>1e3)throw Error('stop');}
let E=Array.from({length:n},()=>[]), choices=[];
visits(P,q,(k,j,z,delta)=>{if(delta<z)choices=[];if(j>=0&&delta<=z)choices.push({j,k});if(k>=0&&Math.min(z,delta)+q===P[k%n]+p)for(const y of choices)E[k%n].push([y.j,k-y.k+1,k]);});
let a=Array(n).fill(1),counts=[];
for(let h=1;h<=horizon;h++){const b=E.map(es=>es.reduce((z,[j])=>z+a[j],0));counts.push([b.reduce((x,y)=>Math.max(x,y),0),b.reduce((s,x)=>s+x,0),b.every((v,i)=>v===a[i])]);a=b;}
return {d,n,E,r:[...r],q,p,it,counts,P:[...P]};}
const assert=(t,m)=>{if(!t)throw Error(m);};
const a=test(12,68,104,223,55),{E,n,r}=a;
assert(a.counts[53][1]===529450&&a.counts[54][2]&&a.counts[54][0]===9,"tree count");
assert(a.it===0,"common bias");
const V=Array(n),ix=new Int32Array(n).fill(-1),stack=[],cycles=[];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function mk(A,B,L){const g=gcd(A,B);return [A/g,B/g,L];}
function calc(i){
 if(V[i])return V[i];
 if(ix[i]>=0){
  const cs=stack.slice(ix[i]);cycles.push(cs.length);
  for(let t=0;t<cs.length;t++){
    let A=0n,eSum=0;
    for(let j=0;j<cs.length;j++){const e=E[cs[(j+t)%cs.length]][0][1];eSum+=e;A=(A<<BigInt(e))+3n**BigInt(j);}
    assert(eSum===223&&cs.length===104,"cycle drift");
    V[cs[t]]=[mk(A,(1n<<BigInt(eSum))-3n**BigInt(cs.length),0)];
  }
  return V[i];
 }
 ix[i]=stack.length;stack.push(i);const values=[];
 for(const [j,e] of E[i])for(const [A,B,L] of calc(j))values.push(mk(3n*A+B,B<<BigInt(e),L+1));
 stack.pop();ix[i]=-1;
 return V[i]??=values;
}
let N=0,mD=0n,mA=0n,maxL=0,maxVs=0;
for(let i=0;i<n;i++){
 const vs=calc(i);maxVs=Math.max(maxVs,vs.length);
 for(const [A,B,L] of vs){
  N++;if(A>mA)mA=A;if(B>mD)mD=B;if(L>maxL)maxL=L;
  assert(B>1n&&B%3n!==0n&&(A-B*BigInt(r[i]))%531441n===0n,"rational address");
 }
}
assert(N===529450&&maxL===68&&maxVs===9&&cycles.join()==="104","full atlas");
assert(mD<3n**231n&&mA<3n**231n,"height");
console.log({counts:a.counts.slice(50),N,maxL,cycles,mA:String(mA),mD:String(mD),maxVs});
