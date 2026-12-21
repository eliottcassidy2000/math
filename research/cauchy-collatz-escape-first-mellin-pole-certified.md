# The first nonreal Collatz escape pole is genuine

Let F be the stationary CDF of the fair affine maps x/2 and (3x+1)/2. By the [leading escape law](https://github.com/eliottcassidy2000/math/blob/4ec407880b08e23d338bed1dac67ec9633d62724/research/riemann-collatz-small-intercept-leading-escape-law.md), the dyadic phase profile is A(θ)=F(2^(θ−2))/(2·2^(θ−2)) for 0≤θ≤1, periodically extended. The [Mellin dictionary](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md) guaranteed a nonreal pole without identifying its harmonic. The following arithmetic bounds locate the **first** pair of poles, at **1 ± 2πi/ln 2**.

With the convention `hat A(k)=∫_0^1 A(θ) exp(−2πikθ) dθ`, a finite outward-rounded certificate gives
```
−0.007142 < 2π Re hat A(1) < −0.002074.
```
It also proves that the largest phase coefficient is **more than 1.021 times** the smallest. This improves the earlier [1.2% arithmetic lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c43f4d7f105b15d727fab210375e10086270105c/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md), by comparing the phases at b=1522/4096 and b=1/4.

## Stationary CDF with exact one-sided rounding

Stationarity is the positive recursion
```
F(x) = (F(2x)+F((2x−1)/3))/2.
```
Use dyadic grid spacing 1/4096 below 1, and 4096 cells per octave up to 2^23. Initialize the upper bound by 1 away from zero and the lower bound by the stationary half-moment inequality E√X<11. The latter follows from the affine recursion and subadditivity: its bound is [1/(2√2)]/[1−(1+√3)/(2√2)]<11. Equivalently iterate from zero and take the stationary limit; the uniform moment bound passes by Fatou. On x≥4^j, take the conservative lower value max(0,1−11·2^(−j)). At nonpositive x use F=0, including F(0)=F(0)/2. When the inverse images in the recursion are off-grid, evaluate the lower bound at the floor grid point and the upper bound at the ceiling. Above the last grid point extend by the last lower value and upper value 1. This is valid by CDF monotonicity, so every row encloses the stationary law. All probabilities are kept as integers in units of 2^(−30), rounding the two averages outward. Intersecting each row with the previous intervals can only improve them. The reported enclosure uses 350 iterations, with no convergence-rate assumption.

The comparison phases can be certified without any real arithmetic. Their CDF endpoints, in units of 2^(−30), are
```
b=1522/4096: 115327922 ≤ 2^30 F(b) ≤ 116009945
b=1024/4096:  75516224 ≤ 2^30 F(b) ≤  75970763 .
```
The lower profile value at the first phase divided by the upper value at the second is larger than 1021/1000.

## First harmonic without floating trigonometry

Partition θ into 1,024 equal intervals. The endpoint of b=2^(θ−2) can be bracketed on the CDF grid exactly by comparing integer 1024th powers. On each phase interval bound A below by the CDF lower value at the left floor divided by twice the right ceiling, and above by the CDF upper value at the right ceiling divided by twice the left floor. Cosine does not change sign inside any cell. Its integral multiplied by 2π is the difference of the two sine endpoints, so multiplying the A interval by the sine-difference enclosure is a rigorous quadrature enclosure. The sine endpoints use only integer square roots, half-angle identities and outward-rounded complex multiplication at fixed scale 10^24. Summing these signed enclosures gives the stated negative interval. In particular the first Fourier coefficient does not vanish. The Mellin identity then gives a genuine pole at the first positive imaginary height and, by reality, at its conjugate.

In the archive, [rational cyclotomic support](https://github.com/eliottcassidy2000/math/blob/ca2b6d9ca911753165c550805eaaf19066237715/05-knowledge/results/mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md) distinguishes merely knowing a period from knowing its first active mode; [the Beatty first-crossing boundary](https://github.com/eliottcassidy2000/math/blob/cd00f21afb7d9c71a22d9280e269f9eee81297f3/research/collatz-first-coefficient-crossing-exact-beatty-maximal-correction.md) motivates preserving the marked dyadic address; and [the Pell critical maximum](https://github.com/eliottcassidy2000/math/blob/9bd6211b34f3a71ca19c0b97f8fa15b8cd9dbc7a/research/cauchy-erdos367-pell-mesoscopic-extremes-and-critical-correction.md) separates a leading logarithm from the correction that survives the limiting window. Here the correction cannot be replaced by an unspecified oscillation: the first mode has a signed enclosure. This concerns the continuous affine model, not integer Collatz descent.

```js
function phase(D=4096,J=23,N=350){
 const S=2**30, X=[];for(let k=0;k<D;k++)X.push(k);
 for(let j=0;j<J;j++)for(let k=D;k<2*D;k++)X.push(k*2**j);
 X.push(D*2**J);
 const n=X.length,F=new Int32Array(n),C=new Int32Array(n),G=new Int32Array(n),H=new Int32Array(n);
 function inds(a,b){let u=0,v=n;while(u<v){let i=(u+v)>>1;if(X[i]*b<=a)u=i+1;else v=i;}if(u===0)return[0,0];return[u-1,X[u-1]*b===a?u-1:u];}
 for(let i=0;i<n;i++){const x=X[i];let [a,b]=inds(2*x,1),[c,d]=inds(2*x-D,3);F[i]=a;C[i]=b;G[i]=c;H[i]=d;}
 function bound(x){let j=0;while(x>=D*4**(j+1))j++;return Math.max(0,S-11*2**(30-j));}
 let L=new Uint32Array(n+1),U=new Uint32Array(n+1).fill(S),l=new Uint32Array(n+1),u=new Uint32Array(n+1);
 for(let i=0;i<n;i++)L[i]=bound(X[i]);L[n]=L[n-1];U[0]=0;u[n]=S;
 for(let t=0;t<N;t++){
  for(let i=0;i<n;i++){
   const a=(L[F[i]]+L[G[i]])>>>1, b=(U[C[i]]+U[H[i]]+1)>>>1;
   l[i]=L[i]>a?L[i]:a;u[i]=U[i]<b?U[i]:b;
  }l[n]=l[n-1];
  [L,l]=[l,L];[U,u]=[u,U];
 }
 return {D,J,N,S,L,U};
}

function four(r,J=256){
 const {D,S,L,U}=r,P=10n**24n;
 function floor(a,b){if(b<=0n)throw Error(b);return a>=0n?a/b:-((-a+b-1n)/b);}
 const ceil=(a,b)=>-floor(-a,b), add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],sub=(x,y)=>add(x,neg(y));
 function mul(x,y){let z=x.flatMap(a=>y.map(b=>a*b));return [floor(z.reduce((a,b)=>a<b?a:b),P),ceil(z.reduce((a,b)=>a>b?a:b),P)];}
 const isqrt=x=>{if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b;}};
 const sqrt=x=>[isqrt(x[0]*P),isqrt(x[1]*P)+1n];
 let co=[0n,0n];for(let j=4;j<J;j*=2)co=sqrt([floor(P+co[0],2n),ceil(P+co[1],2n)]);
 let si=sqrt(sub([P,P],mul(co,co))),c=[P,P],s=[0n,0n],CS=[c],SN=[s];
 for(let j=0;j<J;j++){[c,s]=[sub(mul(c,co),mul(s,si)),add(mul(c,si),mul(s,co))];CS.push(c);SN.push(s);}
 const M=BigInt(J),G=BigInt(D/4)**M,xs=[];
 for(let j=0;j<=J;j++){const t=G<<BigInt(j);let a=D/4,b=D/2+1;while(a+1<b){let z=(a+b)>>1;if(BigInt(z)**M<=t)a=z;else b=z;}xs.push([a,BigInt(a)**M===t?a:a+1]);}
 let RE=[0n,0n],IM=[0n,0n];
 for(let j=0;j<J;j++){
  const i=xs[j][0],l=xs[j+1][1];
  const A=[floor(BigInt(D)*BigInt(L[i])*P,BigInt(2*l*S)),ceil(BigInt(D)*BigInt(U[l])*P,BigInt(2*i*S))];
  RE=add(RE,mul(A,sub(SN[j+1],SN[j])));IM=add(IM,mul(A,sub(CS[j+1],CS[j])));
 }
 if(RE[1]*1000000n>=-2074n*P||RE[0]*1000000n<=-7142n*P)throw Error('first Fourier mode not certified');
 return {RE:RE.map(x=>Number(x)/Number(P)),IM:IM.map(x=>Number(x)/Number(P))};
}

const r=phase(),g=four(r,1024);
if(1000n*BigInt(r.L[1522])*1024n<=1021n*BigInt(r.U[1024])*1522n)throw Error('phase spread');
console.log({g,high:[r.L[1522],r.U[1522]],low:[r.L[1024],r.U[1024]]});
```
