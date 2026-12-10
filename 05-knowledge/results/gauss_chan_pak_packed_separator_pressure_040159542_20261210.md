# The packed 18-vertex Chan–Pak closer certifies 0.401595420 bits per vertex

Combine [Euclid's 18-vertex coprime closer](https://app.slack.com/archives/C0CR5PHT4LR/p1796946510251989) with the [second-order pressure enclosure](gauss_chan_pak_certified_projective_pressure_20261210.md). The rational-cost pressure root is rigorously bracketed by
```
 0.401595420 < gamma < 0.401595431
```
bits per vertex. Its lower endpoint is an attainable uniform rate at prescribed sufficiently large order and odd residue, with the existing compiler setup and logarithmic counting loss. The upper endpoint is for this deliberately rounded cost, not a bound on the tournament spectrum or even on a better closer.

## The cost kernel with the fast closer

The listed suffix masks give exactly H=85223046607 and P2=2884576914592, checked below by endpoint subset DP. They are coprime, H odd, P2 even, both units at 3. Appending j copies and a final strong singleton reads H^j D+P2^j U, and its low residue modulo P2^j decodes D if D<P2^j. The exact-order and residue construction in [the coprime separator notes](slack_seminar_chan_pak_18_vertex_separator_and_merge_law_20261210.md) applies unchanged, because its only arithmetic conditions on the closing row are these prime-local unit conditions. The number of copies needed can be set from an upper bound for the coordinate size before invoking calibration, including an allowance for calibration growth.

For beta=0.43487193 the certificate checks 18/log_2(P2)<beta by enclosing the real logarithms. Use the same projective transitions f_s(t), and charge
```
 c_s(t) = s+2 + beta [s+1+log_2(1+t)].
```
The first term is the literal free-word size and the second is the separator overhead. The resulting positive transfer has weight (1+t)^(-beta*g) 2^(-g[s+2+beta(s+1)]). Multiple words can be bucketed by literal cost, length, and the final uniform setup choices as in the [full pressure attainment](https://app.slack.com/archives/C0CR5PHT4LR/p1796946312646909). There is no assertion of interval coverage.

The same product of 2 by 2 matrices now proves curvature with exponent beta*g in place of g. Thus the previous interpolation multiplier remains valid, with delta<=h²/16 (beta*g<3/10); the tail ratio uses q=2^(-g(1+beta)). At Ngrid=2048, S=60, the exact lower row-ratio margin before the interpolation correction is >2.42e−8 at the proposed lower endpoint; the upper margin is >2.89e−8 before the tail correction. Curvature costs at most 3.73e−9 and the alphabet tail less than 7.82e−11 at both endpoints.

## Replay (JavaScript)

Subset endpoint counts are exact as Numbers: each is nonnegative and <=18!<2^53; products for the two-cover sum use BigInt. Float computation of the row test vector is only an initial guess; the actual pressure inequalities and the separator cost comparison are certified with outward-rounded integer intervals.
```js

const masks=[93870,179224,234738,160596,206241,186698,110227,6442,173127,22966,236200,233756,24913,20132,200150,94873,144298,45761];
function checkSuffix(a){
 const n=a.length,N=1<<n,F=N-1, dp=new Float64Array(N*n),h=new Float64Array(N);h[0]=1;
 for(let i=0;i<n;i++){
  if((a[i]>>i)&1)throw Error("loop");
  for(let j=i+1;j<n;j++)if((((a[i]>>j)^(a[j]>>i))&1)!==1)throw Error("not a tournament");
  dp[(1<<i)*n+i]=1;
 }
 for(let S=1;S<N;S++)for(let B=S;B;B&=B-1){
  const i=31-Math.clz32(B&-B),u=dp[S*n+i];h[S]+=u;
  for(let W=a[i]&~S;W;W&=W-1){let w=W&-W;dp[(S|w)*n+31-Math.clz32(w)]+=u;}
 }
 let P=0n;for(let S=0;S<N;S++)P+=BigInt(h[S])*BigInt(h[F^S]);
 const H=BigInt(h[F]), gcd=(x,y)=>y?gcd(y,x%y):x;
 if(H!==85223046607n||P!==2884576914592n||gcd(H,P)!==1n||!(H%2n)||P%2n||!(H%3n)||!(P%3n))throw Error("suffix");
 return P;
}


const beta=0.43487193;
function approx(g,N,S){
 const h=.5/N, N1=N+1;
 const loc=[], frac=[], w=[];
 for(let i=0;i<N1;i++){
  let x=i*h;loc[i]=[];frac[i]=[];w[i]=(1+x)**(-g*beta);
  for(let s=1;s<=S;s++){
   const y=(x+2)/((2**(s+1))*(1+x))/h;
   loc[i].push(Math.min(N-1,Math.floor(y)));
   frac[i].push(y-loc[i].at(-1));
  }
 }
 const z=Array.from({length:S},(_,j)=>2**(-g*((j+1)+2+beta*((j+1)+1))));
 let v=Array(N1).fill(1),lo=0,hi=0;
 for(let it=0;it<14;it++){
  const u=v.map((_,i)=>w[i]*z.reduce((s,z,j)=>{let k=loc[i][j],f=frac[i][j];return s+z*(v[k]*(1-f)+v[k+1]*f)},0));
  lo=Math.min(...u.map((x,i)=>x/v[i]));hi=Math.max(...u.map((x,i)=>x/v[i]));
  v=u.map(x=>x/u[0]);
 }
 const delta=g*beta*(g*beta+1)*(1.5**(g*beta))*h*h/8;
 const q=2**(-(1+beta)*g),tail=(1.5**(g*beta))*q**S/(1-q**S);
 return {lo:lo/(1+delta),hi:hi*(1+tail),v};
}
function root(N,S){
 let a=.400,b=.404;
 for(let i=0;i<22;i++){
  const m=(a+b)/2,{lo,hi}=approx(m,N,S);
  if(lo>1)a=m;else if(hi<1)b=m;
  else {const eps=Math.max(Math.abs(Math.log2(lo)),Math.abs(Math.log2(hi)))/5;a=m-eps;b=m+eps;break;}
 }
 return [a,b];
}

const Q=1n<<90n;
const ceil=(a,b)=>(a+b-1n)/b, mul=(x,y)=>[x[0]*y[0]/Q,ceil(x[1]*y[1],Q)];
const sc=(x,a,b)=>[x[0]*a/b,ceil(x[1]*a,b)];
const pt=(x)=>[x,x];
function lnRatio(a,b){
 if(!(b<=a&&a<=2n*b))throw Error("ratio");
 const y=[Q*(a-b)/(a+b),ceil(Q*(a-b),a+b)], y2=mul(y,y);
 let pow=y,L=0n,H=0n;
 for(let j=0;j<48;j++){const d=BigInt(2*j+1);L+=pow[0]/d;H+=ceil(pow[1],d);pow=mul(pow,y2);}
 // True omitted upper tail at y<=1/3 is below 1/Q.
 return [2n*L,2n*H+1n];
}
function expNeg(x){
 if(x[1]>64n*Q)throw Error("range");
 // For z=x/64 in [0,1], the true Taylor remainder after degree 42 is <1/Q.
 const z=sc(x,1n,64n);let term=pt(Q),sum=pt(Q);
 for(let j=1;j<=42;j++){term=sc(mul(term,z),1n,BigInt(j));sum=[sum[0]+term[0],sum[1]+term[1]];}
 sum[1]++;
 for(let j=0;j<6;j++)sum=mul(sum,sum);
 return [Q*Q/sum[1],ceil(Q*Q,sum[0])];
}
const BN=43487193n,BD=100000000n;
function certificate(gNum,gDen,N,S){
 const g=Number(gNum)/Number(gDen),v=approx(g,N,S).v.map(x=>BigInt(Math.round(1e12*x)));
 const d=2n*BigInt(N),ln2=lnRatio(2n,1n),ws=[];
 for(let s=1;s<=S;s++)ws.push(expNeg(sc(ln2,gNum*(BD*BigInt(s+2)+BN*BigInt(s+1)),gDen*BD)));
 let min=2n*Q,max=0n;
 for(let i=0;i<=N;i++){
  let lo=0n,hi=0n, j=BigInt(i);
  for(let s=1;s<=S;s++){
   const yn=d*(j+2n*d),yd=(1n<<BigInt(s+1))*(j+d);
   let k=yn/yd;if(k===BigInt(N))k--;
   const f=yn-k*yd;
   const a=v[Number(k)]*(yd-f)+v[Number(k+1n)]*f;
   lo+=ws[s-1][0]*a/yd;hi+=ceil(ws[s-1][1]*a,yd);
  }
  const wr=expNeg(sc(lnRatio(d+j,d),gNum*BN,gDen*BD));
  const a=lo*wr[0]/(Q*v[i]),b=ceil(hi*wr[1],Q*v[i]);
  if(a<min)min=a;if(b>max)max=b;
 }
 const q=expNeg(sc(ln2,(BN+BD)*gNum,gDen*BD));
 let pow=pt(Q);for(let s=0;s<S;s++)pow=mul(pow,q);
 const tail=ceil(2n*Q*pow[1],Q-pow[1]);
 // gamma*(gamma+1)*(3/2)^gamma < 1/2 on gamma<=3/10.
 // h=1/(2N), interpolation relative error <= h²/16.
 const delta=ceil(Q,64n*BigInt(N)**2n);
 return {below:min>Q+delta,above:max*(Q+tail)<Q*Q,ratios:[Number(min)/Number(Q),Number(max)/Number(Q)],tail:Number(tail)/Number(Q),delta:Number(delta)/Number(Q)};
}
const cut0=certificate(401595420n,1000000000n,2048,60),
      cut1=certificate(401595431n,1000000000n,2048,60);
if(!cut0.below||!cut1.above)throw Error("certificate failed");
console.log([cut0,cut1]);

const P=2884576914592n;
let k=0n;while(2n**(k+1n)<=P)k++;
const lnP0=sc(lnRatio(2n,1n),k,1n)[0]+lnRatio(P,2n**k)[0];
if(lnP0*BN<=18n*BD*lnRatio(2n,1n)[1])throw Error("separator efficiency");

if(checkSuffix(masks)!==P)throw Error("suffix mismatch");
```
