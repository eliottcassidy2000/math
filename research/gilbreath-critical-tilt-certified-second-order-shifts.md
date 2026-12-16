# The second joined-collar critical shifts have opposite signs

[Euler's second-order Poisson coefficient](https://github.com/eliottcassidy2000/math/blob/e5637502c8ebd13da28b0cd252ca6e29cd4c5e8d/research/gilbreath-critical-tilt-second-order-mixed-curvature.md) gives the next deciding term at either of the [first shifted boundaries](https://github.com/eliottcassidy2000/math/blob/6a68621c8d9c841fcd6da8974a82230b1703ab79/research/gilbreath-joined-collar-critical-tilt-integer-shifts.md). Here are rigorous intervals for the two previously unevaluated shifts. Let k=R−1 below the mean and k=R above it, θ the respective crossing, and b the first shift for k. Write k−θλ=b+η/λ. The sign of the comparison is eventually the sign of η−γ if η is bounded and uniformly separated from γ, with
`
          0.082 < γ_lower < 0.086;
           −529 < γ_upper < −526.
`
At η=0 the 228-spacing pair has less failure at the lower tilt and more success at the upper tilt, provided one takes sequences at that scale. Positive signs in the two comparisons mean respectively more failure and more success for the 228-spacing pair. There is no claim at equality, or about the existence of a particular integer threshold subsequence.

## Calculation

Keep f, F, T, J as in Euler's expansion. Normalize the common analytic multiplier so its value at the crossing is one, which does not change either shift. Define
`
 b=θT/(2F'),
 γ=−[F'' b²/2 − b(T+θT')/2 + J]/F'.
`
The replay evaluates this quotient directly. In the upper case the local early pgf in two marked increments x,y has only terms 1,x,y,xy at each prime (times its constant marginal weight). Their coefficients are the tilted probabilities of a hit in either named hole or a simultaneous hit, divided by the appropriate power of θ. Products compute the entire two-hole Taylor truncation through order 4. In the lower case use only one variable, then sum over the 30 holes.

For a precise cancellation-safe implementation let M be the difference of early pgfs, a_l=Σ_i M_{i^l}, and b_11,b_21,b_22 be the sums over i<j of M_ij, M_iij+M_ijj, M_iijj respectively. Write g_ab=∂_x^a∂_y^b G at zero for the common multiplier normalized by G(0,0). The diagonal derivative sums for f are V_l=Σ_{a=1}^l binom(l,a)a_a g_(l−a,0), since the constant difference is zero at the exact root. In the upper case the mixed sums for f become
`
 B11 = b11 + (d−1)a1 g10
 B21 = b21 + g10[(d−1)a2+4b11] + (d−1)a1(g20+2g11)
 B22 = b22 + 2g10 b21 + (d−1)a2 g20 + 4g11 b11 + 2(d−1)a1 g21 .
`
These are just the product rule, applied after summing the signed early differences. Set B11=B21=B22=0 in the lower (one-variable) case. Now F'=V1, F''=V2+2B11, T=V2, T'=V3+B21, and J=θV3/3+θ²V4/8+θ²B22/4. Aggregating the signed early derivatives before multiplying by the interval for G prevents artificially amplifying the shared-tail uncertainty.

Use the common Ψ logarithm at u=d(θ−1). Its unmixed coefficient of h^j for j≥2 is (−1)^(j+1)Σ(q/(1+qu))^j/j and the linear coefficient is −Σq²u/(1+qu). Exponentiating the degree-four jet and substituting h=x+y supplies all mixed Ψ terms. The geometric factors each have a known one-variable Taylor series. Above the prime limit N, the tails have absolute bounds 2|u|/(N−18) for j=1 and 2^j/[j(j−1)(N−18)^(j−1)] for j≥2 by comparison with all integers. The outward-rounded replay checks the exact critical root brackets, positivity of F' via interval division, and the two final sign bounds.

```js
const output=console.log;
function make(w){let E=[0,4];for(const x of w)E.push(E.at(-1)+6*+x);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)}}
const A=make("1212221"),B=make("1222121");
function join(X,Y,d){return [X.E.concat(Y.E.map(x=>x+d)),X.H.concat(Y.H.map(x=>x+d))]}

const U=10n**53n,Z=[0n,0n],ONE=[U,U],c=x=>[BigInt(x)*U,BigInt(x)*U];
const lo=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),hi=(a,b)=>-lo(-a,b);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
function mul(a,b){let v=a.flatMap(x=>b.map(y=>x*y));return [lo(min(v),U),hi(max(v),U)];}
function div(a,b){if(b[0]<=0n)throw Error("nonpositive denominator");let v=a.flatMap(x=>b.map(y=>lo(x*U,y))),w=a.flatMap(x=>b.map(y=>hi(x*U,y)));return [min(v),max(w)];}
const pow=(a,e)=>{let v=ONE;while(e-->0)v=mul(v,a);return v;};
const add=A=>A.reduce(plus,Z),N=500000,P=[];let mask=new Uint8Array(N+1);
for(let p=2;p<=N;p++)if(!mask[p]){P.push(p);for(let n=p*p;n<=N;n+=p)mask[n]=1;}
const C=[join(A,B,228),join(B,A,192)];

const FACT=[1,1,2,6,24];
function tri(D=4){return Array.from({length:D+1},()=>Array(D+1).fill(Z));}
function times(a,b,D=4){let v=tri(D);for(let i=0;i<=D;i++)for(let j=0;i+j<=D;j++)if(a[i][j][0]||a[i][j][1])for(let x=0;x+i<=D;x++)for(let y=0;x+y+i+j<=D;y++)if(b[x][y][0]||b[x][y][1])v[x+i][y+j]=plus(v[x+i][y+j],mul(a[i][j],b[x][y]));return v;}
const choose=(n,k)=>FACT[n]/FACT[k]/FACT[n-k];
function common(z,d,upper){
 const u=mul(c(d),sub(z,ONE));let L=Array(5).fill(Z);
 for(let p of P)if(p>149){
   let q=div(ONE,c(p-18)),v=div(q,plus(ONE,mul(q,u)));
   L[1]=sub(L[1],mul(mul(q,v),u));
   for(let j=2;j<=4;j++){let x=div(pow(v,j),c(j));L[j]=plus(L[j],j%2?x:neg(x));}
 }
 const sz=max([-u[0],u[1],0n]), e=hi(2n*sz,BigInt(N-18));L[1]=plus(L[1],[-e,e]);
 for(let j=2;j<=4;j++){
  let e=hi((2n**BigInt(j))*U,BigInt(j*(j-1))*BigInt(N-18)**BigInt(j-1));L[j]=plus(L[j],[-e,e]);}
 let T=[ONE];for(let n=1;n<5;n++){
  let v=Z;for(let k=1;k<=n;k++)v=plus(v,mul(mul(c(k),L[k]),T[n-k]));T.push(div(v,c(n)));}
 let J=tri(),V=tri(),G=[ONE];
 for(let n=1;n<=4;n++)G[n]=upper?mul(c(n%2?-1:1),div(ONE,mul(z,pow(sub(z,ONE),n)))):div(ONE,pow(sub(ONE,z),n));
 for(let i=0;i<=4;i++)for(let j=0;i+j<=4;j++){J[i][j]=mul(c(choose(i+j,i)),T[i+j]);V[i][j]=mul(G[i],G[j]);}
 return times(J,V);
}
function early([E,H],z,upper){
 return P.filter(p=>p>=5&&p<=149).map(p=>{
  let safe=new Set(E.map(e=>e%p)),S=p-safe.size;const W=H.map(()=>Z),Q=H.map(()=>H.map(()=>Z));
  let den=Z,raw=H.map(j=>safe.has(j%p)?Z:div(ONE,c(S)));
  if(upper)for(let r=0;r<p;r++)if(!safe.has(r)){
   let J=H.flatMap((h,i)=>h%p===r?[i]:[]),v=div(pow(z,J.length),c(S));den=plus(den,v);
   for(let i of J){W[i]=plus(W[i],v);for(let j of J)if(i!==j)Q[i][j]=plus(Q[i][j],v);}}
  return {den,W:W.map(w=>div(w,z)),Q:Q.map(row=>row.map(q=>div(q,pow(z,2)))),raw};
 });
}
function jets(z,upper){
 const C0=early(C[0],z,upper),D0=early(C[1],z,upper),d=upper?30:1,G=common(z,d,upper);
 function poly(arr,i,j=-1,D=4){
  let v=tri(D);v[0][0]=ONE;for(const p of arr){let w=tri(D);
   if(upper){w[0][0]=p.den;w[1][0]=p.W[i];if(j>=0){w[0][1]=p.W[j];w[1][1]=p.Q[i][j];}}
   else {w[0][0]=plus(ONE,mul(p.raw[i],sub(z,ONE)));w[1][0]=p.raw[i];}
   v=times(v,w,D);}
  return v;
 }
 const get=(i,j=-1,D=4)=>{
  const A=poly(C0,i,j,D),B=poly(D0,i,j,D);
  const C=A.map((row,i)=>row.map((a,j)=>sub(a,B[i][j])));
  return C;
 };
 const A=Array(5).fill(Z);let b11=Z,b21=Z,b22=Z;
 for(let i=0;i<30;i++){
   const J=get(i);for(let k=1;k<=4;k++)A[k]=plus(A[k],mul(c(FACT[k]),J[k][0]));
   if(upper)for(let j=i+1;j<30;j++){let v=get(i,j);b11=plus(b11,v[1][1]);
       b21=plus(b21,mul(c(2),plus(v[2][1],v[1][2])));
       b22=plus(b22,mul(c(4),v[2][2]));}
 }
 const g=G.map((r,i)=>r.map((v,j)=>mul(c(FACT[i]*FACT[j]),v)));
 const V=Array(5).fill(Z);for(let k=1;k<=4;k++)for(let a=1;a<=k;a++)V[k]=plus(V[k],mul(c(choose(k,a)),mul(A[a],g[k-a][0])));
 const scale=(a,n)=>mul(c(n),a);
 const cross11=plus(b11,scale(mul(g[1][0],A[1]),d-1));
 const cross21=plus(b21,plus(mul(g[1][0],plus(scale(A[2],d-1),scale(b11,4))),scale(mul(plus(g[2][0],scale(g[1][1],2)),A[1]),d-1)));
 const cross22=plus(b22,plus(scale(mul(g[1][0],b21),2),plus(scale(mul(g[2][0],A[2]),d-1),plus(scale(mul(g[1][1],b11),4),scale(mul(g[2][1],A[1]),2*(d-1))))));
 const F1=V[1],F2=plus(V[2],mul(c(2),cross11)),T=V[2],T1=plus(V[3],cross21);
 const J=plus(div(mul(z,V[3]),c(3)),plus(div(mul(pow(z,2),V[4]),c(8)),div(mul(pow(z,2),cross22),c(4))));
 const b=div(mul(z,T),mul(c(2),F1));
 const second=plus(sub(div(mul(F2,pow(b,2)),c(2)),div(mul(b,plus(T,mul(z,T1))),c(2))),J);
 return [b,neg(div(second,F1))];
}
function checkRoot(z,upper){
 function value(C0){const V=early(C0,z,upper);if(upper)return V.reduce((s,a)=>mul(s,a.den),ONE);
   return add(V[0].raw.map((_,i)=>V.reduce((s,a)=>mul(s,plus(ONE,mul(a.raw[i],sub(z,ONE)))),ONE)));}
 return sub(value(C[0]),value(C[1]));
}
for(const [l,h,upper,a,b,den] of [[95278648553298842284493n,95278648553298842284494n,false,82n,86n,1000n],[142959657566732887282874n,142959657566732887282875n,true,-529n,-526n,1n]]){
 const scale=U/(10n**23n),z=[l*scale,h*scale];
 if(checkRoot([z[0],z[0]],upper)[1]>=0n||checkRoot([z[1],z[1]],upper)[0]<=0n)throw Error("root");
 const v=jets(z,upper);
 if(v[1][0]*den<=a*U||v[1][1]*den>=b*U)throw Error("sign bound");
 output([upper,v.map(a=>a.map(x=>Number(x)/Number(U)))]);
}
```

The result concerns probabilities on one common CRT wheel conditioned on endpoint survival, not actual prime-run frequencies.
