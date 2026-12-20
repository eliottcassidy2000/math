# Which random cap-seven phase mixtures are Bernoulli sums?

[The conditional after-span law](https://github.com/eliottcassidy2000/math/blob/43db7316d7d202833763c30b38952567c2b43100/research/euler-gilbreath-wheel-real-rooted-bernoulli.md) is a Bernoulli sum when the first phase is fixed. Now average instead over all marked-compatible phases through 110, as in [the six-shape wheel census](https://github.com/eliottcassidy2000/math/blob/b80944be652ca84da5708592aa809e4477b497bd/research/cauchy-gilbreath-cap-seven-uniform-wheel-ranking-concave-order.md), and apply the remaining wheel. Exactly **one of the six reversal pairs** has a Poisson-binomial missing-hole law: the actual record's shape, `765154515673` and its reversal. It has that law at every cutoff at least 110. Each of the other five pairs fails at *every* cutoff at least 110, not merely at the initial wheel.

| Representative word | Degree | Negative real roots at 110 | Negative real roots at 131 |
|---|---:|---:|---:|
| 724272427242 | 7 | 5 | 5 |
| 651545154515 | 9 | 7 | 7 |
| 724272427246 | 8 | 4 | 6 |
| 765154515451 | 9 | 7 | 7 |
| 376515451545 | 10 | 6 | 6 |
| 765154515673 | 11 | 11 | 11 |

All roots counted in the table are simple. These are distributions of counts; even for the one successful mixture this does not make the named holes independent.

## Finite front and permanent tail

The unsigned integer coefficients are computed by OR-ing named coverage masks with multiplicity, starting with the six words. A primitive integer Sturm sequence counts negative roots exactly: each elimination multiplies by the absolute leading coefficient, so the sign is that of the rational remainder, and dividing by a positive content is harmless. For a nonnegative-coefficient PGF all real roots are nonpositive, so real-rootedness is equivalent to a finite sum of independent Bernoulli variables in distribution. In fact a Bernoulli-sum representation with infinitely many nonzero parameters is impossible for these finite supports.

Euler's derivative representation for each next prime shows more than preservation: the **number of nonreal roots counted with multiplicity cannot increase**. Reverse to degree \(d=p-13\) and differentiate. If a degree-\(d\) real polynomial has \(m\) real roots with multiplicity, its derivative has at least \(m-1\) by Rolle, including repeated roots. Reversing back discards only zeros at zero; these are real. Hence it suffices to prove that each of the five exceptional laws has a nonreal pair from 200,000 onward, and the result then holds at every preceding cutoff. The successful record law follows from the same derivative argument and the table at 110.

For the tail write \(q\) for the single-hole probability of surviving the primes after 110 and \(U\) for the surviving count. Use coefficients \(c_j=\mathbb E[\binom Uj]/q^j\) in \(F(z)=\sum c_j z^j\), an affine change from the PGF which preserves reality of roots. At a prime with \(b=1/(p-13)\), its coefficient multiplier is \(L_j(b)=(1-jb)/(1-b)^j\). Enclose the coefficients at \(P=200000\) in directed fixed-point integer intervals. To certify **all** later phases of the evolution, write \(s_2=\sum_{p>P} b^2\) over the additional primes used. Then \(s_2\le 1/(P-13)\). Also
\[
1-L_j(b)=j(j-1)\int_0^b t(1-t)^{-j-1}\,dt.
\]
For \(n=\deg F\), put \(D_*=(1-1/(P-13))^{-n-1}\). The product of future multipliers differs from \(1-\binom j2s_2\) by at most \(\binom j2(D_*-1)s_2+\tfrac12[\binom j2 D_*s_2]^2\): first compare each multiplier's loss with \(\binom j2 b^2\), then use the pairwise-overlap bound for the product of complementary losses.

This controls the entire polynomial as the lower fixed-point polynomial plus leading perturbation \(-s_2 z^2 F''(z)/2\), using the lower polynomial for that expression as well, plus interval rounding and the stated remainder. The checker uses Rouché on five rational disks strictly above the real line. On each boundary the linear Taylor term of the lower polynomial exceeds the rest of its Taylor series, the structured perturbation, and all coefficient errors combined. Thus a nonreal root stays in that disk at every later cutoff. The first disk has center \(-2.688+0.682i\), radius \(0.099\); all five are specified in the replay. The computation uses BigInt inequalities only (the final printed ratios are informational).

## Standalone replay

```js
const text=console.log;

const words=["724272427242","651545154515","724272427246","765154515451","376515451545","765154515673"];
const ps=[];for(let p=2;p<=110;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
const A=words.map(w=>{
 const Z=[0];for(let d of w)Z.push(Z.at(-1)+2*+d);
 const P=ps.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>Z.every(x=>(x+r)%p))]);
 const H=Array.from({length:Z.at(-1)-1},(_,i)=>i+1).filter(x=>!Z.includes(x)&&P.every(([p,a])=>a.length!==1||(x+a[0])%p));
 const pop=new Uint8Array(1<<H.length);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
 let f=new Map([[0,1n]]);
 for(const [p,rs]of P)if(rs.length>1){
  const masks=new Map();for(const r of rs){const m=H.reduce((a,x,i)=>a|((x+r)%p?0:1<<i),0);masks.set(m,1n+(masks.get(m)??0n));}
  const nex=new Map();for(const [a,b]of f)for(const [x,y]of masks){const m=a|x;nex.set(m,(nex.get(m)??0n)+b*y);}f=nex;
 }
 const C=Array(H.length+1).fill(0n);for(const [m,n]of f)C[H.length-pop[m]]+=n;
 while(!C.at(-1))C.pop();
 return C.map(String);
});


const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
function norm(a){while(a.length&&!a.at(-1))a.pop();const d=a.reduce(gcd,0n);return d>1n?a.map(x=>x/d):a;}
function negRem(x,y){
 const h=y.at(-1),v=h<0n?-h:h,s=h<0n?-1n:1n;
 while(x.length>=y.length){
  const j=x.length-y.length,w=x.at(-1)*s;
  x=norm(x.map((r,i)=>v*r-(i>=j?y[i-j]*w:0n)));
 }
 return x.map(q=>-q);
}
function sturm(a){
 let b=norm(a.slice(1).map((x,i)=>BigInt(i+1)*x));
 let l=[a];while(b.length){const c=negRem(l.at(-1),b);l.push(b);b=c;}
 const varAt=v=>{let b=0n,n=0;for(const w of v)if(w){if(b&&w*b<0n)n++;b=w;}return n};
 return [varAt(l.map(r=>r.at(-1)*(r.length%2?1n:-1n)))-varAt(l.map(r=>r[0])),l.at(-1).length-1];
}
const step=(a,p)=>norm(a.map((v,j)=>v*BigInt(p-13-j)+(a[j+1]??0n)*BigInt(j+1)));


const expected=[[5,0],[7,0],[4,0],[7,0],[6,0],[11,0]];
let B=A.map(a=>norm(a.map(BigInt)));
if(JSON.stringify(B.map(sturm))!==JSON.stringify(expected))throw Error("110 root counts");
for(const p of [113,127,131]) B=B.map(a=>step(a,p));
const changed=[[5,0],[7,0],[6,0],[7,0],[6,0],[11,0]];
if(JSON.stringify(B.map(sturm))!==JSON.stringify(changed))throw Error("131 root counts");


const P=200000, D=1000n, S=10n**34n, centers=[[-2688,682,99],[-2970,1034,93],[-3122,549,60],[-2372,423,58],[-11709,2520,296]];
const ceil=(a,b)=>(a+b-1n)/b, abs=x=>x<0n?-x:x, L1=([x,y])=>abs(x)+abs(y);
const comb=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
const sieve=new Uint8Array(P+1);for(let p=2;p*p<=P;p++)if(!sieve[p])for(let q=p*p;q<=P;q+=p)sieve[q]=1;
const tail=BigInt(P-13), etc=[];
// At cutoff P track the normalized factorial polynomial with c0=1 and c1 constant.
for(const [id,row] of AA.entries())if(id<5){
 const a=row.map(BigInt),n=a.length-1,T=a.reduce((s,x)=>s+x,0n),pp=BigInt(n);
 const c=a.map((_,i)=>a.reduce((s,x,j)=>s+(j>=i?comb(j,i)*x:0n),0n));
 const lo=c.map(x=>x*S/T),hi=c.map(x=>ceil(x*S,T));
 for(let p=111;p<=P;p++)if(!sieve[p]){
   const d=BigInt(p-13);
   for(let i=2;i<=n;i++){const j=BigInt(i),num=(d-j)*d**(j-1n),den=(d-1n)**j;lo[i]=lo[i]*num/den;hi[i]=ceil(hi[i]*num,den);}
 }
 const [x,y,h]=centers[id].map(BigInt);let R=0n;while(R*R<x*x+y*y)R++;R+=h;
 const X=[1n],Y=[0n];for(let i=1;i<=n;i++){X.push(X[i-1]*x-Y[i-1]*y);Y.push(X[i-1]*y+Y[i-1]*x);}
 // Taylor coefficients of the lower polynomial around the center, in common denominator S D^n.
 const tv=a.map((_,j)=>{let r=0n,u=0n;for(let i=j;i<=n;i++){const k=lo[i]*comb(i,j)*D**BigInt(n-i+j);r+=k*X[i-j];u+=k*Y[i-j];}return [r,u];});
 const pow=j=>BigInt(j);
 // Common scale S D^(2n).
 const margin=(abs(tv[1][0])>abs(tv[1][1])?abs(tv[1][0]):abs(tv[1][1]))*h*D**(pp-1n)
  -tv.reduce((s,z,j)=>s+(j===1?0n:L1(z)*h**pow(j)*D**(pp-pow(j))),0n);
 const rounding=hi.reduce((s,c,j)=>s+(c-lo[j])*R**pow(j)*D**(2n*pp-pow(j)),0n);
 const dig2=tv.reduce((s,z,j)=>s+(j<2?0n:L1(z)*comb(j,2)*h**pow(j-2)*D**(pp-pow(j))),0n)*R*R;
 // d>=P-12 so (1-b)^(-n-1) <= (tail/(tail-1))^(n+1); sum b^2 <= 1/tail.
 const u=tail**(pp+1n),v=(tail-1n)**(pp+1n);
 const big=2n*(v*tail)**2n;
 let err=(rounding*tail+dig2)*big;
 for(let j=2;j<=n;j++){
   const J=comb(j,2);
   const t1=2n*J*(u-v)*v*tail, t2=J*J*u*u;
   err+=hi[j]*R**pow(j)*D**(2n*pp-pow(j))*(t1+t2)*tail;
 }
 if(h>=y||margin<=0n||margin*big*tail<=err)throw Error(JSON.stringify([id,Number(err)/Number(big*tail*margin)]));
 etc.push([id,Number(err)/Number(big*tail*margin)]);
}
text(etc);

```
