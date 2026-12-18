# The first mixed 144 Collatz joins take 40 ordinary moves

This sharpens the [33-move exclusion](./collatz-144-six-to-two-mark-33-move-pell-exclusion.md). Start at the named minimum in the fifth-split chart (the six-halving square-mark predecessor and t=0 mod 8 are assumed). Ask to reach a two-halving 144 square-mark source without any descent below the minimum. No word works through 39 ordinary moves; exactly two words work at 40:

    A: (1,2,1,2,1,1,2,2,1,1,1,1,1,1,1,5)
    B: (1,2,1,2,1,1,2,2,1,1,1,2,1,1,2,3).

The norm equation is X²−D Y²=N, with X=(7·3^floor(k/2))u and Y=2^floor(H/2)v for k odd moves and H halvings. Here D=469·3^(1−(k mod 2))·2^(H mod 2) and N=−7(7·3^k+469·C+67·2^H)/(48·3^(k mod 2)). For each norm choose a displayed norm-one unit P+Q√D. Scaling and sign normalize Y into [0, √(|N|(P+1)/(2D))]. Exact checks of the candidate integral representatives and the independent modular unit orbits are below, with the phase compatibility rejoined by CRT on the **exponents**. For the two surviving words the norm field is √1407, and witness parameters X+Y√1407 are respectively

    (60165+2768√1407)(3751+100√1407)^3069924
    (29211+2440√1407)(3751+100√1407)^2022502.

The root pins imply both marked endpoints; odd integer target after applying the word's affine formula implies all intermediate shortcuts are exact (reduce one intermediate numerator modulo each successive power of 2, using 3 invertible). The seeds from the two displayed exponents have 23,792,999 and 15,675,107 decimal digits respectively; direct BigInt replays additionally checked these paths and the no-descent condition. Alternatively, on each displayed word the intermediate slope is at least one and the affine intercept is positive, giving no descent.

The 1440 read separates these shortest joins: terminal v² mod 10 is 4 or 9 for A, and 0 or 5 for B. The former has square phase 4 mod 5 and the latter 0. Thus B cannot feed either of the shortest 21-move two-halving words (both need 1 or 4 mod 5). A passes that read, which does not by itself prove an integral composition. This is a sharp spacing result for the named marks, not a cycle exclusion.

```js

const mod=(a,m)=>(a%m+m)%m;
const ranges=[5,7,9,11,13,17,19,23,25,29,31,37,41,49,59,67,81,125,343];
const tests=ranges.map(m=>{
 const S=new Set(),T=new Set();
 for(let u=0;u<67*m;u++){
  if(u%3===0||m%3!==0){
    if((u*u-35369)%67===0)S.add(mod((48*u*u+1)/67,m));
  }
 }
 for(let v=0;v<7*m;v++)if([3,4].includes(v%7))T.add(mod((144*v*v-1)/7,m));
 return [m,[...S], [...T]];
});
function run(cap){
 const counts={}, rows={}; 
 function dfs(w,B,A,C,K){
   if(w.length){
 if(A*242049787+C < B*242049787 && A<B)return;
    const g=Math.min(65536,16*B);
    let alive=mod(A*25339+C-B*41,g)===0;
    for (const [m,S,T] of tests) {
      const Y=new Set(T.map(y=>B*y%m));
      if(!S.some(x=>Y.has(mod(A*x+C,m)))){alive=false;break}
    }
    if(alive){const r={w,K,B,A,C}; (rows[K]??=[]).push(r);}
   }
   for (let a=1; a+1+K<=cap; a++) {
    if(w.length===0 && a!==1)continue;
    // Allow arbitrary terminal tests to fail; prune only incompatible known m dyadic trajectory on extension.
    const b=B*2**a, aa=A*3, cc=3*C+B;
    if(mod(aa*25339+cc-b,Math.min(65536,2*b)))continue;
    dfs([...w,a],b,aa,cc,K+a+1);
   }
 }
 dfs([],1,1,0,0);return rows;
}

function inspect(o){
 const H=Math.log2(o.B), k=o.w.length, q=k%2, h=H%2;
 const D=469*(q?1:3)*(h?2:1), l=7*3**Math.floor(k/2), r=2**Math.floor(H/2);
 const N=-7*(7*o.A+469*o.C+67*o.B)/(48*(q?3:1));
 const [P,Q]=({469:[137215,6336],938:[17151,560],1407:[3751,100],2814:[21762805,410254]})[D];
 let lim=Math.ceil(Math.sqrt((-N)*(P+1)/(2*D)))+2;
 if(2n*BigInt(D)*BigInt(lim)**2n<BigInt(-N)*BigInt(P+1))throw Error("box");
 const dB=BigInt(D),nB=BigInt(N);
 const seeds=[];for(let y=0;y<=lim;y++){
  const s=N+D*y*y;if(s<0)continue;
  const x=Math.round(Math.sqrt(s));if(BigInt(x)**2n===nB+dB*BigInt(y)**2n)seeds.push([x,y],[-x,y]);
 }
 function orbit(x,y,m,test){
  const M=BigInt(m),p=BigInt(P),b=BigInt(Q),c=BigInt(Q*D);
  let X=(BigInt(x)%M+M)%M,Y=BigInt(y)%M;const u=X,v=Y;let t=0;const hits=[];
  do{if(test(Number(X),Number(Y)))hits.push(t);[X,Y]=[(p*X+c*Y)%M,(b*X+p*Y)%M];t++;}while(X!==u||Y!==v);
  return [t,hits];
 }
 const surviving=[];
 const inv=Array.from({length:4096},(_,i)=>i).find(i=>i*l%4096===1);
 for(const [x,y] of seeds){
  const tests=[];
  for(const [m,f] of [
   [3*l/7,(x,y)=>x===0],
   [4096,(x,y)=>[51,4045,2099,1997].includes(x*inv%4096)],
   [7*r,(x,y)=>x%7===0&&y%r===0&&[3,4].includes(y/r)],
   [67,(x,y)=>(x*x-35369*(l%67)**2)%67===0],
  ]){
   const [t,hit]=orbit(x,y,m,f);tests.push({m,t,hit});if(!hit.length)break;
  }
  if(tests.length===4&&tests.every(t=>t.hit.length))surviving.push({x,y,tests});
 }
 return {K:o.K,N,D,l,r,lim,seeds,surviving};
}

function power(x,y,t,M){
  let a=3751n,b=100n;
  const f=(a,b,x,y)=>[(a*x+1407n*b*y)%M,(a*y+b*x)%M];
  for(;t;t>>=1){if(t&1)[x,y]=f(a,b,x,y);[a,b]=f(a,b,a,b);}
  return [x,y];
}
const got=[];
for(const o of Object.values(run(40)).flat()){
  const z=inspect(o);
  for(const s of z.surviving){
    const [a,b,c]=s.tests;
    if(a.hit.length!==1||c.hit.length!==1||b.t!==c.t)throw Error("unexpected clock");
    let t=a.hit[0];
    while(t%c.t!==c.hit[0])t+=a.t;
    if(!b.hit.includes(t%b.t))continue;
    const period=a.t*c.t, M=10n*BigInt(z.r);
    if(o.K!==40||z.D!==1407||period!==6718464)throw Error("unexpected word");
    const ph=[];
    for(let i=0;i<2;i++){
      const [,y]=power(BigInt(s.x),BigInt(s.y),t+i*period,M);
      ph.push(Number((y/BigInt(z.r))**2n%10n));
    }
    if(power(1n,0n,period*2,M).join()!=="1,0")throw Error("phase period");
    got.push([z.N,s.x,s.y,t,...ph]);
  }
}
if(JSON.stringify(got)!==JSON.stringify([
 [-7160359143,60165,2768,3069924,4,9],
 [-7160359143,-60165,2768,3648540,9,4],
 [-7523432679,29211,2440,2022502,5,0],
 [-7523432679,-29211,2440,4695962,0,5],
 [-7523432679,387261,10580,5189049,0,5],
 [-7523432679,-387261,10580,1529415,5,0]
]))throw Error("mixed join list");

```
