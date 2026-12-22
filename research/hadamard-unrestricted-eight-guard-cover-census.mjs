// Global eight-guard doubling-cover census. Node.js, no dependencies.
const req=(x,m='check failed')=>{if(!x)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const c={};for(let n=2;n<=32;n++){let x=2**n-1,F=[];for(let q=3;q*q<=x;q+=2)if(x%q===0){F.push(q);while(x%q===0)x/=q}if(x>1)F.push(x);c[n]=F.filter(p=>{let y=2,k=1;while(y!==1){y=y*2%p;k++}return k===n})}
const cap=8;let nodes=0,hi=0,found=[],hist=Array(cap+1).fill(0),maxL=0;
// T stores all compatible intersections of earlier classes, with inclusion-exclusion signs.
function go(D,R,L,U,T){
 nodes++;hist[D.length]++;maxL=Math.max(maxL,L);
 if(!U){found.push([D,R,L]);return}
 let rem=cap-D.length;if(!rem)return;
 let H=Math.floor(rem*L/U);hi=Math.max(hi,H);
 for(let d=D.at(-1)||2;d<=H;d++){
  if(d<=32&&D.filter(x=>x===d).length>=c[d].length)continue;
  const g=gcd(L,d),LL=L/g*d;req(Number.isSafeInteger(LL*256));
  const A=T.map(([m,a,s])=>[m,a,s,gcd(m,d)]).map(([m,a,s,b])=>{let q=d/b,i=0;if(q>1){for(i=1;(m/b*i)%q!==1;i++);}return [m,a,s,b,q,i,m*q]});
  for(let r=0;r<g;r++){
   let u=U*(LL/L),V=[];
   for(let [m,a,s,b,q,i,mm] of A)if((r-a)%b===0){
    let t=((r-a)/b*i)%q;if(t<0)t+=q;V.push([mm,a+m*t,-s]);u-=s*(LL/mm);
   }
   req(Number.isSafeInteger(u)&&u>=0);
   if(u>0&&rem===1)continue;
   go([...D,d],[...R,r],LL,u,T.concat(V));
  }
 }
}
go([],[],1,1,[[1,0,1]]);
let minimal=found.filter(([D,R,L])=>D.every((d,i)=>{for(let n=R[i];n<L;n+=d)if(D.every((e,j)=>i===j||n%e!==R[j]))return true;return false}));
req(nodes===1296497&&hi===128&&maxL===503880&&found.length===10594&&minimal.length===536);
const lists={36:[3,5,7,13,19,37,73,109],40:[3,5,11,17,31,41,61681],48:[3,5,7,13,17,97,241,257,673],64:[3,5,17,257,641,65537,6700417],72:[3,5,7,13,17,19,37,73,109,241,433,38737],96:[3,5,7,13,17,97,193,241,257,673,65537,22253377],128:[3,5,17,257,641,65537,6700417,274177,67280421310721]};
function prime(p){if(p<2n)return false;if(p%2n===0n)return p===2n;for(let q=3n;q*q<=p;q+=2n)if(p%q===0n)return false;return true}
function order(p){let x=2n,j=1;while(x!==1n){x=x*2n%p;j++;if(j>128)throw Error('bad order')}return j}
for(let [d,F] of Object.entries(lists)){let x=(1n<<BigInt(d))-1n,cs=[];for(let p of F.map(BigInt)){req(x%p===0n&&prime(p));while(x%p===0n)x/=p;if(order(p)===Number(d))cs.push(String(p))}req(x===1n);c[d]=cs}
for(let n=2;n<=32;n++)c[n]=c[n].map(String);
const pow=(a,n,p)=>{let v=1n;while(n){if(n&1n)v=v*a%p;a=a*a%p;n>>=1n}return v};
function crt(P,R,D){let x=0n,M=1n;for(let i=0;i<P.length;i++){let p=BigInt(P[i]),y=(p-pow(2n,BigInt((D[i]-R[i])%D[i]),p))%p;let z=(y-x%p+p)%p*pow(M%p,p-2n,p)%p;x+=z*M;M*=p}if(x===0n)x=M;if(x%2n===0n)x+=M;return [x,M]}
let seen=new Set(),out=[];
for(let [D,R,L] of minimal){
 req(D.every(d=>c[d]));
 function assign(P){if(P.length===D.length){for(let t=0;t<L;t++){let Q=R.map((r,i)=>(r+t)%D[i]);let key=P.map((p,i)=>[BigInt(p),Q[i]]).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0).map(v=>v.join(':')).join(',');if(seen.has(key))continue;seen.add(key);let [x,M]=crt(P,Q,D);req(P.every((p,i)=>(x*pow(2n,BigInt(Q[i]),BigInt(p))+1n)%BigInt(p)===0n));out.push({x,y:2n*M-x,M,P,Q,D,L});}return}
 for(let p of c[D[P.length]])if(!P.includes(p))assign([...P,p])}
 assign([])
}
const period={},exact={},patterns=new Set();let maxOverlap=0;
for(let a of out){
 const hits=Array(9).fill(0),privateN=Array(a.D.length).fill(0);
 for(let t=0;t<a.L;t++){let J=a.D.flatMap((d,i)=>t%d===a.Q[i]?[i]:[]);hits[J.length]++;if(J.length===1)privateN[J[0]]++}
 req(hits[0]===0&&privateN.every(v=>v>0));req(hits.slice(3).every(v=>v===0));
 maxOverlap=Math.max(maxOverlap,hits.findLastIndex(v=>v>0));let k=a.D.length+':'+a.L;period[k]=(period[k]||0)+1;patterns.add(a.D.join(','));
 if(hits[1]===a.L)exact[a.D.join(',')]=(exact[a.D.join(',')]||0)+1;
 req(a.D.every(d=>{while(d%2===0)d/=2;while(d%3===0)d/=3;return d===1}));
 // Verify two disjoint chains of compatible rectangles via graph coloring.
 let color=Array(a.D.length).fill(-1);for(let i=0;i<color.length;i++)if(color[i]<0){color[i]=0;let q=[i];for(let z=0;z<q.length;z++){let v=q[z];for(let w=0;w<color.length;w++)if(w!==v&&(a.Q[v]-a.Q[w])%gcd(a.D[v],a.D[w])===0){if(color[w]===-1){color[w]=1-color[v];q.push(w)}else req(color[w]!==color[v])}}}
}
const min=k=>out.reduce((a,b)=>a[k]<b[k]?a:b);
req(out.length===36752&&maxOverlap===2&&min('x').x===78557n&&min('y').y===509203n);
req(exact['2,4,8,16,32,64,64']===64&&exact['2,4,8,16,32,64,128,128']===256&&exact['2,4,8,16,48,48,96,96']===192&&Object.keys(exact).length===3);
req(period['8:72']===22464&&period['8:96']===11904&&period['8:128']===256);
console.log({hist,nodes,hi,maxL,total:out.length,patterns:patterns.size,period,exact,maxOverlap,plus:min('x').x,minus:min('y').y});
