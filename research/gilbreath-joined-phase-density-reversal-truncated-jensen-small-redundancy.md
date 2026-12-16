# Joined collar phase reversal down to redundancy seven

For the two [joined optimal CRT banks](https://github.com/eliottcassidy2000/math/blob/e9bcdb9c95800f9e472e270824855504dfaede28/research/gilbreath-joined-robust-cover-phase-density-asymptotic.md), the closer spacing 192 gives more optimal phases for **every R>=6** and smaller endpoint-conditioned density for **every R>=7**. The [R>=20 result](https://github.com/eliottcassidy2000/abstract-structures/blob/1963d01b299206485d5cb37bc775b459c510f050/concepts/guarded-computation/gilbreath-joined-robust-collar-phase-asymptotic.md) covers the tail; the finite verification here is R=6,...,19. Phase counts at R=4,5 and density at R=4,5,6 are not settled here.

## Keep the overloaded cases finite

For loads d_i, the normalized allocation weight is the product of F(d_i)=(R)_(d_i)/R^d_i when all d_i<=R and zero otherwise. Ordinary log Jensen sees minus infinity as soon as one overloaded choice is possible. Use the finite extension F(d)=F(R)ρ^(d−R) at d>R, for 0<ρ<=1/R. The extension remains log-concave on the integers. Its expected product has a Jensen lower bound from the individual hole-load distributions (each one is an independent-strike Poisson binomial).

Now subtract the overloading contribution: a union bound gives the probability of any d_i>R, while log-concavity bounds the extended product on an overload by taking one load at R+1 and balancing all remaining strikes over the other 29 holes. Transferring a unit from a larger coordinate to a smaller one can only increase the product. This subtraction gives a rigorous lower bound even where untruncated log Jensen is unavailable.

For an upper bound on the actual expectation, the balanced load product suffices in most cases. In the two tight cases compute the exact joint load distribution on just four holes for A at R=6 and five for B at R=7. Discard any selected overload; for each other selected load vector balance the remaining strikes over the unobserved holes. This marginal convolution avoids enumerating the full CRT bank.

The replay compares only rational certificates. For Jensen's geometric mean, round the exponents upward to multiples of 1/1024 (all factors are at most one). This gives a rational 1024th power. A floating-point guess merely chooses a dyadic lower candidate: its power is checked exactly against the rational before using it. Ratios include the primorial factorial prefactor, endpoint-survival counts, and the three extra factors p−18 at spacing 192. These are composite-certificate comparisons, not observed prime frequencies.

```js
const calc=(d,which)=>{
const A=[0,4,10,22,28,40,52,64,70],B=[0,4,10,22,34,46,52,64,70], [X,Y]=which==="AB"?[A,B]:[B,A],E=[...X,...Y.map(x=>x+d)];
const H=[...new Set([...Array.from({length:35},(_,i)=>2*i),...Array.from({length:35},(_,i)=>d+2*i)])].filter(x=>!E.includes(x)&&x%3!==2);
const P=[];for(let p=2;p<=2000;p++)if(!P.some(q=>p%q===0))P.push(p);
const C=P.filter(p=>p>=5&&p<=(d+70)/2).map(p=>{
 const map=Array.from({length:p},(_,r)=>({r,h:H.flatMap((h,i)=>h%p===r?[i]:[])})).filter(x=>!E.some(e=>e%p===x.r));
 let m=Math.max(...map.map(x=>x.h.length));return {p,m,D:map.filter(x=>x.h.length===m)};
});
return {E,H,P,C};
};
const [A,B]=[[228,"AB"],[192,"BA"]].map(([d,w])=>{
 const {E,H,P}=calc(d,w),q=Array(34).fill(0n);
 const C=P.filter(p=>p>=5&&p<=149).map(p=>{const Y=Array.from({length:p},(_,r)=>H.flatMap((h,i)=>h%p===r?[i]:[])).filter((_,r)=>!E.some(e=>e%p===r));const m=Math.max(...Y.map(y=>y.length));return [Y.filter(x=>x.length===m),Y.length,m];});
 let N=1n,V=1n,T=0;for(const [W,e,m] of C){N*=BigInt(W.length);V*=BigInt(e);T+=m;}
 for(let h=0;h<H.length;h++){
  let L=[1n];
  for(const [W] of C){
   const a=BigInt(W.filter(x=>x.includes(h)).length),b=BigInt(W.length)-a;
   L=L.concat(0n).map((x,j)=>x*b+(j?L[j-1]*a:0n));
  }
  L.forEach((x,j)=>q[j]+=x);
 }
 return {N,V,T,q};
});
const ps=[];for(let p=2;ps.length<650;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const mul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
const pw=(a,n)=>[a[0]**BigInt(n),a[1]**BigInt(n)];
const div=(a,b)=>[a[0]*b[1],a[1]*b[0]];
const sub=(a,b)=>[a[0]*b[1]-a[1]*b[0],a[1]*b[1]];
const gt=(a,b)=>a[0]*b[1]>a[1]*b[0];
const fl=a=>Number(a[0])/Number(a[1]);
const lg=n=>{const s=String(n),p=Math.min(s.length,15);return Math.log(Number(s.slice(0,p)))+(s.length-p)*Math.log(10);};
const f=(r,j)=>{let g=1n;for(let i=0;i<j;i++)g*=BigInt(r-i);return [g,BigInt(r)**BigInt(j)];};
const bal=(r,S,n)=>{const k=Math.floor(S/n),t=S%n;return mul(pw(f(r,k),n-t),pw(f(r,k+1),t));};
function J(X,r,e){
 const rho=[1n,1n<<BigInt(e)];
 if(gt(rho,[1n,BigInt(r)]))throw Error("nonconcave");
 const Q=1024n;let p=[1n,1n],bad=0n;
 for(let d=0;d<X.q.length;d++)if(X.q[d]){
   const a=mul(f(r,Math.min(d,r)),pw(rho,Math.max(0,d-r)));
   p=mul(p,pw(a,(Q*X.q[d]+X.N-1n)/X.N));
   if(d>r)bad+=X.q[d];
 }
 const guess=Math.exp((lg(p[0])-lg(p[1]))/Number(Q));
 const z=[BigInt(Math.floor(.999*guess*2**52)),1n<<52n];
 if(gt(pw(z,Q),p))throw Error("bad root approximation");
 const prob=[bad<X.N?bad:X.N,X.N];
 const lost=mul(prob,mul(mul(f(r,r),rho),bal(r,X.T-r-1,29)));
 return sub(z,lost);
}

function upper(d,w,r,I){
 const {E,H,P}=calc(d,w), C=P.filter(p=>p>=5&&p<=149).map(p=>{
  const Y=Array.from({length:p},(_,j)=>H.flatMap((h,i)=>h%p===j?[i]:[])).filter((_,j)=>!E.some(x=>x%p===j));
  return Y.filter(x=>x.length===Math.max(...Y.map(y=>y.length)));
 });
 const B=r+1,k=I.length,T=C.reduce((s,c)=>s+c[0].length,0);
 let V=new Map([[0,1n]]), N=1n;
 for(const W of C){
  N*=BigInt(W.length);
  const masks=new Map();
  for(const y of W){const m=I.reduce((s,v,i)=>s+(y.includes(v)?B**i:0),0);masks.set(m,1n+(masks.get(m)||0n));}
  const V1=new Map();
  for(const [a,n] of V)for(const [b,v] of masks){
   if(b&&I.some((_,i)=>Math.floor(a/B**i)%B===r&&Math.floor(b/B**i)%B))continue;
   V1.set(a+b,n*v+(V1.get(a+b)||0n));
  }
  V=V1;
 }
 let U=0n;for(const [x,n] of V){let s=0,p=1n;for(let i=0;i<k;i++){const a=Math.floor(x/B**i)%B;s+=a;p*=f(r,a)[0];}
  const m=Math.floor((T-s)/(30-k)),j=T-s-m*(30-k);
  if(m>r||(m===r&&j))continue;
  p*=f(r,m)[0]**BigInt(30-k-j);if(j)p*=f(r,m+1)[0]**BigInt(j);U+=n*p;
 }
 return [U,N*BigInt(r)**BigInt(T)];
}
for(let r=6;r<20;r++){
 const ex=r===6?[23,16]:r===7?[7,6]:r===8?[3,3]:r<=16?[4,4]:[5,5];
 const a=J(A,r,ex[0]),b=J(B,r,ex[1]);
 const m=BigInt(30*r-80),p=ps.slice(30*r-45,30*r-42).map(x=>BigInt(x-18)).reduce((a,b)=>a*b,1n);
 const K=[(m+1n)*(m+2n)*(m+3n)*B.N,BigInt(r)**3n*A.N];
 const ua=r===6?upper(228,"AB",r,[27,2,17,12]):bal(r,A.T,30);
 const ub=r===7?upper(192,"BA",r,[17,27,2,12,24]):bal(r,B.T,30);
 const countLower=div(mul(K,b),ua), densityUpper=div(mul(mul(K,[A.V,B.V*p]),ub),a);
 if(!gt(countLower,[1n,1n])||(r>=7&&!gt([1n,1n],densityUpper)))throw Error("threshold "+r);
 console.log(r);
}

```
