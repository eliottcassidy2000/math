# Two-hole laws give the second joined-collar phase coefficient

In the [joined-collar phase expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/1963d01b299206485d5cb37bc775b459c510f050/concepts/guarded-computation/gilbreath-joined-robust-collar-phase-asymptotic.md), the prime phases are independent before imposing the deficits. Normalize away the factorials, and write S=Σ_j binom(d_j,2), Q=Σ_j d_j(d_j−1)(2d_j−1)/6. Direct expansion of the falling-factorial product gives
```
E[product_j (R)_(d_j)/R^d_j]
 = 1−E[S]/R + E[S²−Q]/(2R²) + O(R^−3).
```
Each summand in E[Q] is a one-hole moment. Each summand in E[S²] uses at most two named holes. For a fixed pair (i,j), each small prime contributes one of four hit pairs (0,0),(1,0),(0,1),(1,1). Multiply these four-term counting laws by convolution, then take the exact weighted moment of the joint hit count. No enumeration of full CRT phase assignments is needed. The diagonal pair is included once, and off-diagonal pairs twice.

Combining those moments with the three factorial-ratio factors (30R−79)(30R−78)(30R−77) gives
```
C_B(R)/C_A(R) = (922640625/1624) ·
  [1 − (6368101/6357960)/R + (15947993419735/2155928285952)/R² + O(R^−3)].
```
The same argument at order j uses only hit laws on at most j holes, because one nonconstant factor involving a hole costs at least one inverse power of R. Thus single-hole marginals price the first correction; two-hole comparisons are sufficient for the second. This is an asymptotic counting identity for the composite-cover phases, not a decision at the undecided small redundancies and not a statement about prime occurrence.

```js

const P=[];for(let p=2;p<=1000;p++)if(!P.some(a=>p%a===0))P.push(p);
function get(w){const E=[0,4];for(const a of w)E.push(E.at(-1)+6*+a);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)};}
const choices=[["1212221","1222121",228],["1222121","1212221",192]];
function profile(w,v,d){
 const A=get(w),B=get(v),E=A.E.concat(B.E.map(x=>x+d)),H=A.H.concat(B.H.map(x=>x+d));
 const G=P.filter(x=>x>=5&&x<=149).map(p=>{
 const B=new Set(E.map(e=>e%p)),R=Array.from({length:p},()=>[]);
 H.forEach((h,i)=>{if(!B.has(h%p))R[h%p].push(i);});
 const c=Math.max(...R.map(a=>a.length));
 return [p,c,R.filter(x=>x.length===c),p-B.size];});
 let den=1n, EP=0n, L=Array(30).fill(0n),T=0,V=1n;
 for(const [p,c,rows,safe] of G){
  const k=BigInt(rows.length),n=H.map((_,i)=>BigInt(rows.filter(a=>a.includes(i)).length));
  EP=EP*k+L.reduce((a,b,i)=>a+b*n[i],0n);
  L=L.map((v,i)=>v*k+n[i]*den);den*=k;T+=c;V*=BigInt(safe);
 }
 const m=H.map((_,i)=>G.filter(x=>x[2].some(a=>a.includes(i))).length);
 return {den,EP,T,V,G,m};
}
function moments(G){
 let total=0n, S=0n,SS=0n,J=0n;
 for(let i=0;i<30;i++)for(let j=i;j<30;j++){
  let z=new Map([[0,1n]]);
  for(const [p,c,Q] of G){
   let a=[0n,0n,0n,0n];for(const v of Q)a[+v.includes(i)+2*(+v.includes(j))]++;
   const zz=new Map();for(const [k,x]of z)for(let t=0;t<4;t++)if(a[t]){
    const n=k+(t&1)+64*(t>>1);zz.set(n,(zz.get(n)??0n)+x*a[t]);}
   z=zz;
  }
  for(const [m,w]of z){const a=BigInt(m%64),b=BigInt(m>>6),s=a*(a-1n)/2n,t=b*(b-1n)/2n;
   if(i===j){S+=w*s;J+=w*a*(a-1n)*(2n*a-1n)/6n;}
   SS+=w*s*t*(i===j?1n:2n);
   if(i===0&&j===0)total+=w;
  }
 }
 if((SS-J)%2n)throw Error('half');
 return [total,S,(SS-J)/2n];
}
const [A,B]=choices.map(v=>moments(profile(...v).G));
function gcd(x,y){return y?gcd(y,x%y):x<0n?-x:x}
function rat(x,y){const g=gcd(x,y);return [x/g,y/g]}
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d), mul=([a,b],[c,d])=>rat(a*c,b*d), neg=([a,b])=>[-a,b];
const a=rat(A[1],A[0]),b=rat(B[1],B[0]),a2=rat(A[2],A[0]),b2=rat(B[2],B[0]);
const D=add(a,neg(b)), f1=rat(-234n,30n),f2=rat(79n*78n+79n*77n+78n*77n,900n);
const result=add(add(add(f2,add(b2,neg(a2))),mul(a,D)),mul(f1,D));
if(result.join()!=="15947993419735,2155928285952")throw Error("coefficient");
```
