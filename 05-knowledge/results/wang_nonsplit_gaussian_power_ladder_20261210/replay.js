// node replay.js
const eq=(x,y)=>{if(x!==y)throw Error(x+" != "+y)};
const mod=(x,p)=>(x%p+p)%p;
const prime=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true};
const rows=[[5,1,1,2,13,6],[5,2,1,2,313,59],
 [29,1,5,2,421,83],[101,1,1,10,5101,2846],
 [13,2,3,2,14281,11425],[17,2,1,4,41761,36568],
 [29,2,5,2,353641,53848]];
const A=[[1n,1n],[1n,-1n]],K=[[1n,-1n],[-1n,-1n]];
function per(M){
 const d=Array(1<<M.length).fill(0n);d[0]=1n;
 for(let s=0;s<d.length-1;s++){
  const i=s.toString(2).replaceAll("0","").length;
  for(let j=0;j<M.length;j++)if(!(s>>j&1)) d[s|(1<<j)]+=d[s]*M[i][j];
 }
 return d.at(-1);
}
for(const [p,s,u,v,L,ans] of rows){
 const l=BigInt(L),q=BigInt(p)**(1n<<BigInt(s));
 eq(prime(BigInt(p)),true);eq(prime(l),true);eq(q+1n,2n*l);
 let x=BigInt(u),y=BigInt(v);eq(x*x+y*y,BigInt(p));
 for(let i=0;i<s;i++)[x,y]=[x*x-y*y,2n*x*y];
 eq(x*x+y*y,q);
 const B=[[y,x],[x,-y]];
 const W=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>
 B[i>>1][j>>1]*A[i&1][j&1]+((i>>1)===(j>>1)?K[i&1][j&1]:0n)));
 eq(mod(per(W),l),BigInt(ans));
 console.log("order "+2n*(q+1n)+": "+ans+" mod "+l);
}
// Direct check: construct F_5, F_25, and F_625 by adjoining nonsquare roots.
// Enumerate the norm-one torus in a further quadratic extension and square it;
// compute its conference diagonal literally, without the elliptic trace formula.
function power(F,a,k){let x=1;while(k){if(k%2)x=F.mul(x,a);a=F.mul(a,a);k=Math.floor(k/2)}return x}
function chi(F,a){return a===0?0:power(F,a,(F.q-1)/2)===1?1:-1}
function extend(F){
 let d=2;while(chi(F,d)!==-1)d++;
 const {q,add,mul}=F;
 return {q:q*q,d,add:(x,y)=>add(x%q,y%q)+q*add(Math.floor(x/q),Math.floor(y/q)),
 mul:(x,y)=>{
 const a=x%q,b=Math.floor(x/q),c=y%q,e=Math.floor(y/q);
 return add(mul(a,c),mul(d,mul(b,e)))+q*add(mul(a,e),mul(b,c));
 }};
}
let F={q:5,add:(a,b)=>(a+b)%5,mul:(a,b)=>a*b%5};
for(const [wantDiag,wantTrace] of [[4,-6],[24,-14]]){
 F=extend(F);const Q=F.q,G=extend(F),H=new Set();
 for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){
  if(F.add(F.mul(a,a),F.mul(Q-1,F.mul(G.d,F.mul(b,b))))===1){
   const z=a+b*Q;H.add(G.mul(z,z));
  }
 }
 eq(H.size,(Q+1)/2);
 let S=0;for(const z of H)S+=chi(F,Math.floor(z/Q));
 eq(Math.abs(S),wantDiag);
 let tr=0;for(let t=0;t<Q;t++)tr-=chi(F,F.add(F.mul(F.mul(t,t),t),F.mul(Q-1,t)));
 eq(Math.abs(tr),Math.abs(wantTrace));
 console.log("direct field check q="+Q+": |diag|="+Math.abs(S)+", trace="+tr);
}
// The polynomial in the power screen can be blind before imposing depth.
for(const [l,expected] of [[97,[8,4,0]],[409,[8,4,4]],[937,[8,0,0]]]){
 const pow=(x,k)=>{let a=1;while(k){if(k%2)a=a*x%l;x=x*x%l;k=Math.floor(k/2)}return a};
 const c=[0,0,0];
 for(let w=1;w<l;w++){
  if((pow(w,8)-12*pow(w,6)-10*pow(w,4)-12*pow(w,2)+1)%l!==0)continue;
  for(let j=0;j<c.length;j++)if(pow(w,(l-1)>>j)===1)c[j]++;
 }
 c.forEach((v,i)=>eq(v,expected[i]));
}
