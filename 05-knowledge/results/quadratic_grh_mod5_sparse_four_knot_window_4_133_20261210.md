# A four-term mod-five GRH sign below 4.133X

December 10, 2026. In the [sparse four-knot criterion](quadratic_grh_mod5_sparse_four_knot_window_4_169_20261210.md), change the lattice and indices to
\[
 b=(1022418/1000000)^2,\qquad J=(0,22,31,32).
\]
With \(t_i=b^{J_i}\), \(w_i=(\prod_{j\ne i}(t_i-t_j))^{-1}\), \(c_i=w_i/w_0\), and \(F(X)=\sum_{p>X}\chi_5(p)p^{-2}(1-X/p)^2\), the one inequality \(\sum_{i=0}^3 c_i F(t_i X)\le0\) for all sufficiently large integers \(X\) is equivalent to GRH for \(\chi_5\). The span is \(b^{32}\approx4.132598<4.133\). The inequality itself remains unproved unconditionally, and no optimal span claim is made.

The same three interpolation moments at powers \(t^0,t^1,t^2\) vanish, so only primes between \(X\) and \(b^{32}X\) contribute. Write \(N(z)=\sum_i c_i z^{J_i}\). Removing its known roots \(1,b,b^2\) leaves a degree-29 polynomial \(Q(z)\); every root of \(Q\) is certified to have modulus below \(b^{-3/2}\). The normalization at \(s=3/2\) is positive. The same paired-zero and tail calculation as in the parent note gives the respective upper bounds \(0.4462803156\) and \(0.0537156772\), for total **0.4999959928**, strictly below 0.5. Those are outward rational bounds, not floating samples at the nominal ordinates. Thus the transfer and its converse use the parent's proof unchanged, with the new exact annulus and budget certificates.

## Bounded-size Schur replay

The length-29 test below does not repeatedly square enormous rational denominators. Normalize \(Q(b^{-3/2}z)\) to be monic, then enclose each coefficient in outward dyadic intervals with scale \(2^{384}\). For a monic polynomial \(P\) of degree \(n\) with constant \(a\), certify \(-1<a<1\), then enclose the monic reduction \((P-a z^nP(1/z))/(z(1-a^2))\). The constant interval passes all 29 strict tests. All rounding is controlled by signed floor and ceiling with integer arithmetic, and each new leading coefficient is exactly 1. This is an integer interval proof of the same Schur implication as the parent note; any uncertain inequality would fail the replay rather than being rounded through. The Mellin budget still uses the same 24 expanded brackets and inherited certified tail beyond 55.


```js
const S=10n**20n,U=10n**10n,D=10n**6n,P=1022418n,Q=1000000n;
const G=[6648453,9831444,11958845,16033821,17566994,19540732,22227405,24588466,26776095,28461035,29707909,33000456,34728812,35868638,38129184,39560572,41842438,44031290,45427300,46492727,48345661,51087751,52125902,53830445].map(BigInt);
const J=[0n,22n,31n,32n],abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
const f=(a,b=1n)=>{let d=gcd(a,b);if(b<0n)d=-d;return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d), neg=([a,b])=>[-a,b],
 mul=([a,b],[c,d])=>f(a*c,b*d), div=([a,b],[c,d])=>f(a*d,b*c),
 sub=(a,b)=>add(a,neg(b)), prod=a=>a.reduce(mul,f(1n));
const up=(n,d)=>(n+d-1n)/d, check=(v,m)=>{if(!v)throw Error(m);};
const B=j=>f(P**(2n*j),Q**(2n*j)), nodes=J.map(B);
const W=nodes.map((a,i)=>div(f(1n),prod(nodes.filter((_,j)=>i!==j).map(b=>sub(a,b)))));
const coeff=W.map(w=>div(w,W[0]));
function integer(a){
 const d=a.reduce((v,[,w])=>v/gcd(v,w)*w,1n), b=a.map(([t,w])=>t*(d/w));const g=b.reduce(gcd,0n);return b.map(x=>x/g);
}
let A=Array.from({length:33},()=>f(0n));J.forEach((j,i)=>A[Number(j)]=coeff[i]);
for(let j=0n;j<=2n;j++){
 const k=A[0], r=div(f(1n),B(j)), next=[k];
 for(let i=1;i<A.length-1;i++)next.push(add(A[i],mul(r,next[i-1])));
 check(add(A.at(-1),mul(r,next.at(-1)))[0]===0n,'moment root'); A=next;
}

const R=2n**384n, floor=(a,b)=>a<0n?-up(-a,b):a/b, ceil=(a,b)=>-floor(-a,b);
const interval=([a,b])=>[floor(a*R,b),ceil(a*R,b)];
const mm=(a,b)=>a<b?a:b, mx=(a,b)=>a>b?a:b;
const mI=(x,y)=>{
 const z=x.flatMap(a=>y.map(b=>a*b));
 return [floor(z.reduce(mm),R),ceil(z.reduce(mx),R)];
};
const sI=([a,b],[c,d])=>[a-d,b-c];
const dI=(x,y)=>{
 check(y[0]>0n,'division denominator');
 const ls=x.flatMap(a=>y.map(b=>floor(a*R,b)));
 const hs=x.flatMap(a=>y.map(b=>ceil(a*R,b)));
 return [ls.reduce(mm),hs.reduce(mx)];
};
const scaled=A.map((a,i)=>mul(a,f(Q**(3n*BigInt(i)),P**(3n*BigInt(i)))));
let sch=scaled.map(a=>interval(div(a,scaled.at(-1))));
let steps=0;
while(sch.length>1){
 const n=sch.length-1,a=sch[0];
 check(-R<a[0]&&a[1]<R,'interval Schur');
 const den=sI([R,R],mI(a,a));
 sch=Array.from({length:n},(_,j)=>j===n-1?[R,R]:dI(sI(sch[j+1],mI(a,sch[n-j-1])),den));
 steps++;
}
const v=integer(J.map((j,i)=>mul(coeff[i],f(Q**(3n*j),P**(3n*j))))),
 norm=abs(v.reduce((a,b)=>a+b)), mass=v.map(abs).reduce((a,b)=>a+b);
check(v.reduce((a,b)=>a+b)>0n,'normalization sign');
const u=P-Q,w=P+Q;
let H=0n;
for(let j=1n;j<=47n;j+=2n)H+=4n*S*u**j/(j*w**j);
const Hmax=H+24n+up(4n*S*u**49n,49n*w**47n*(w*w-u*u));
function cos(x){
 let n=S,d=1n,c=S;
 for(let j=1n;j<=150n;j++){
  n*=x*x;d*=S*S*(2n*j-1n)*(2n*j);
  c+=(j%2n?-1n:1n)*(n/d);
 }
 return [c,151n+up(n*x*x,d*S*S*301n*302n)];
}
let budget=0n;
for(const g of G){
 let best=v.reduce((s,t)=>s+t*t,0n)*S;
 for(let k=0;k<4;k++)for(let l=k+1;l<4;l++){
   const e=J[l]-J[k],x=e*H*g/D,y=up(e*Hmax*(g+1n),D),[c,r]=cos(x),
    m=2n*v[k]*v[l], error=r+y-x;
   best+=m*c+abs(m)*error;
 }
 const a=4n*105n**2n*D**6n*U**2n*best,
 d=S*norm**2n*[3n,5n,7n].reduce((t,k)=>t*(4n*g*g+k*k*D*D),1n);
 let l=0n,h=2n*U;while(h-l>1n){let m=(h+l)/2n;if(m*m*d>=a)h=m;else l=m;}
 check(h*h*d>=a,'square root');budget+=h;
}
const tail=up(U*315n*mass,80000n*norm), total=budget+tail;
check(total*2n<U,'total budget');check(P**64n*1000n<4133n*Q**64n,'span');
console.log({steps, finite:budget.toString(), tail:tail.toString(), bits:total.toString()});

```
