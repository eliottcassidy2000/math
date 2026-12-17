# A genuine cross-prime phase obstruction on the 82-repair atlas

Start with the [985 fixed-prefix square repairs](https://github.com/eliottcassidy2000/math/blob/54fb7edac863c8aa95027099c8e793f59df6dc5f/research/collatz-71-75-shared-join-fixed-prefix-square-repairs-excluded-through-82.md) and [Euler's 1,730 repaired-word/orbit rows](https://github.com/eliottcassidy2000/math/blob/338ccc8e7ef5a5b9978b4611d2b54d0bbe3dd88f/research/collatz-shared-prefix-82-joint-orbit-five-independent-veto-bank.md). An additional distinction is whether the exponents chosen at different primes must themselves agree.

At primes **13 and 29**, exactly **49** of the 1,730 rows pass both square tests together at each prime, but cannot pass them at both primes on one exponent. All 49 are 12/13 rows. On **29** of those rows, each rival separately can be square at *both* primes on a common exponent. Thus neither retaining both rivals at each local place nor retaining both prime addresses separately for each rival detects the full obstruction. Of the 29 strongest rows, counts by original ternary cylinder (in the order 1525968851543, 2223648235511, 486557943308, 1533077019260) are 3,9,11,6. The exact maximum number of additional cross-prime vetoes from any subset of the eight primes through 31 is 49, attained by {13,29}.

For example, use original v=1525968851543 and repaired v=52363285418123 mod 68630377364883 at cap 79. In units of the *same* marked stride and from the *same* exponent origin, both local periods are seven:

| prime | Left square phases | Right square phases | Joint phases |
| --- | --- | --- | --- |
| 13 | {0,2,4} | {1,2,3} | {2} |
| 29 | {0,3,6} | {1,2,3,4,5} | {3} |

The left marginal still admits phase 0 globally and the right marginal still admits phases 1,2,3. The product-square condition requires phase 2 and phase 3 modulo seven at once.

## What it does not buy in the full exclusion

Across all 1,730 rows the least maximal prime is still 31 and five primes are still necessary, even with exact same-exponent gluing across the full bank. The unique five-prime one-endpoint bank is {7,11,17,29,31}. With the joint test there is exactly one additional five-prime bank: {11,17,19,29,31}. It already works without cross-prime gluing if a whole square-by-square projection is tested per prime. At cap 31 gluing adds no third optimal bank. On 5/13, separate and joint cross-prime tests give the same optimum (earliest cap 23 at six primes, or four through 29). On 12/13 alone, the first cap is 31 and four primes suffice. These are statements about the named prefix repair atlas only; no extrapolation to other words.

## Exact replay

For each repaired word pair and each allowed marked subray, recover the least nonnegative ternary phase t0 by the exact digit lift once. At every odd prime use the same integral point multiplied by the unit at that exponent, then the same exact exponent increment. Record the sets L,R and B=L∩R of indices modulo its local period. For a queried bank, test all indices modulo the lcm of its orders. This is equivalent to the precise CRT compatibility criterion, without treating choices modulo a common factor as independent. Our largest local period through cap 31 is 11. No test uses one of the primes dividing the fixed rational seed denominator.

```js
const R=(()=>{
function normOne(D,M){
 let A=0n;while((A+1n)*(A+1n)<=D)A++;
 let m=0n,d=1n,a=A,C=[];
 do{m=d*a-m;d=(D-m*m)/d;a=(A+m)/d;C.push(a)}while(a!==2n*A);
 const L=C.length,N=L*(L&1?2:1);
 let p=1n,r=0n,q=0n,s=1n;
 for(let k=0;k<N;k++){const u=k===0?A:C[(k-1)%L];[p,r]=[(u*p+r)%M,p];[q,s]=[(u*q+s)%M,q];}
 return {L,U:[p,q]};
}
function mul(D,[a,b],[c,d],M){return [(a*c+D*b*d)%M,(a*d+b*c)%M]}
function power(D,a,k,M){let b=[1n,0n];while(k){if(k&1n)b=mul(D,b,a,M);a=mul(D,a,a,M);k>>=1n;}return b}
function val(x,p){if(x===0n)return "≥cap";let k=0;while(x%p===0n){x/=p;k++;}return k;}


const certs=[
["5,13",5,113n,85n,203925n,21257640n,[18008697289626458961461397250n,50734763773610780517650785n]],
["12,13",12,10657n,13349n,1068347n,2657205n,[45991060386863781512450716977387766531572181309216776207189169907525956747788357664143593316656017140481071148038850n,9434165888624350955170217413382745570217630487843381141690389894308537629217100720263346519278448945597607631815n]]
];

const A=[[5,125995n,-2281206375n,113n,85n,32n,80n,15290200741155840000000n],[12,23765110n,-669167250n,10657n,13349n,4096n,5n,90125923284567360000000n]],M=2n**100n,X0=1019n+512n*3n**14n*12n, S=8192n*3n**14n;
const md=(x,m)=>(x%m+m)%m, inv=(a,m)=>{let z=0n,w=1n;for(let b=m;a;){let q=b/a;[b,a]=[a,b%a];[z,w]=[w,z-q*w];}return md(z,m);};
function row(k){const [i,D,N,a,b,t,s,H]=A[k],[name,,a0,b0,e,,P]=certs[k],u=normOne(D,M).U;
 const root=mul(D,P,power(D,u,e,M),M);
 const B=(w)=>md((t*w*inv(27875n**2n,M)-b)*inv(a,M),M);
 const x0=B(root[0]**2n);
 return {i,D,N,a,b,t,s,H,Odd:H>>BigInt(val(H,2n)),e,P,u,root,x0,B};}
function forward(x,k){
 let w="",O=1n,T=1n;
 for(let i=0;i<k;i++){
  const b=x&1n;w+=String(b);T*=2n;if(b){O*=3n;x=(3n*x+1n)/2n;}else x/=2n;
  if(w.endsWith("111")||O<=T)return {ok:false,j:i+1,w};
 }
 return {ok:true,w};
}
function extend(x,k,L){
 const t=forward(x,k);if(!t.ok)return null;if(k===L)return [x,t.w];
 for(const b of [1n,0n]){const a=extend(x+(b<<BigInt(k)),k+1,L);if(a)return a;}return null;
}
const W=[[5,"693064755647","22876792454961",71,65,"00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],[5,"7208444259323","22876792454961",71,70,"00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"],[12,"1525968851543","2541865828329",75,70,"000000101110010101011101100100110111110011011011110001110111101111111111111","0000100011110100100110111101000011111010101011111111111111001101111111"],[12,"2223648235511","2541865828329",75,70,"000000101110010101011101100100110111110011011011110111110110110110111111111","0000100011110100100110111101000011111010101011111111010111111111110111"],[12,"486557943308","2541865828329",75,70,"001001000110101001101101010101011001110110111101111000111011110111111111111","0000100011110100100110111101000011111010101011111111111111100110111111"],[12,"1533077019260","2541865828329",75,70,"001001000110101001101101010101011001110110111101111011111011011011011111111","0000100011110100100110111101000011111010101011111111101011111111111011"]];

function menus(W,all=false,max=82){
 const mod=(a,m)=>(a%m+m)%m;
 function check([j,v0,P0,l,k,w,t],col){
  const v=BigInt(v0),p=BigInt(P0),s=8192n*3n**14n,x0=1019n+512n*3n**14n*12n;
  const d=col?13:j, word=col?t:w, r=word.match(/1+$/)[0].length;
  const xs=x0+s*v, X=s*p;
  let y=xs,A=X;
  for(let i=0;i<d;i++){if(A%2n)throw Error("forward affine");if(y%2n){y=(3n*y+1n)/2n;A=3n*A/2n;}else{y/=2n;A/=2n;}}
  for(const c of word.slice(0,-r)){if(c==="0"){y*=2n;A*=2n;}else{if(y%3n!==2n||A%3n)throw Error("known legal");y=(2n*y-1n)/3n;A=2n*A/3n;}}
  const out=[];
  function floor(z0,zm){for(let h=0;h<=30;h++)if(z0*2n**BigInt(h)<zm*3n**BigInt(h))return h;throw 0;}
  const r0=floor(A,X),lb0=floor(3n*A,X);
  if(r0!==r)throw Error("known r");
  let n=0;
  function visit(y,A,x,X,n0,b,B,word){
   if(!n0){
    if(/* shortest odd square, with paired terminal halvings stripped */!word.endsWith("101")||A>=X||mod(y,8n)!==1n)return;
    if(y<=0n||A%8n!==0n)throw Error("positive or local precision");
    out.push([word,String(b),String(B),String(y%8n)]);return;
   }
   if(A*2n**BigInt(n0)>=X*3n**BigInt(n0))return;
   // The final three moves of an odd square continuation are OEO.
   if(n0>=4||n0===2)visit(y*2n,A*2n,x,X,n0-1,b,B,word+"0");
   if(n0===2)return;
   let d=0n;
   if(A%3n===0n){if(y%3n!==2n)return;visit((2n*y-1n)/3n,2n*A/3n,x,X,n0-1,b,B,word+"1");return;}
   while((y+A*d)%3n!==2n)d++;
   visit((2n*(y+A*d)-1n)/3n,2n*A,x+X*d,X*3n,n0-1,b+B*d,B*3n,word+"1");
  }
  for(n=lb0;n<=Math.min(r+27,max-word.length+r);n++){visit(y,A,xs,X,n,v,p,"");if(out.length&&!all)break;}
  return {i:j,d,v:v0,r,lb:lb0,total:out.length?word.length-r+n:null,extra:n-r,menus:out};
 }
 return W.flatMap(w=>[check(w,0),check(w,1)]);
}

function seed(r,k,p){
 const key=[r.D,p].join(),u=P3Cache.get(key)??normOne(r.D,p).U;P3Cache.set(key,u);const [X,Y]=mul(r.D,r.P,power(r.D,u,r.e+r.Odd*k,p),p);
 return [md((r.t*X*X*inv(27875n**2n,p)-r.b)*inv(r.a,p),p),X,Y];
}
function digitLift(f,p,s,n,x){
 let k=0n,h=1n,m=p**BigInt(s);
 if(md(f(k,m)-x,m))throw Error("base");
 for(let j=0;j<n;j++){m*=p;const q=[];for(let d=0n;d<p;d++)if(!md(f(k+h*d,m)-x,m))q.push(d);
 if(q.length!==1)throw Error("local digit");k+=h*q[0];h*=p;}
 return [k,h];
}

const R=menus(W,true,82),out=[],pr=[7n,11n,13n,17n,19n,23n,29n,31n];
function ep(y,w,p){const i=inv(3n,p);for(const b of w)y=md(b==="1"?(2n*y-1n)*i:2n*y,p);return y;}
function forwardPair(x,p,j){let y=x,X=X0,a=[];const i=inv(2n,p);for(let d=1;d<=13;d++){if(X&1n){X=(3n*X+1n)/2n;y=md((3n*y+1n)*i,p);}else{X/=2n;y=y*i%p;}if(d===j||d===13)a.push(y);}return a;}
const UCache=new Map(),P3Cache=new Map();
const PCache=new Map(), RAW=[];
function merge(Q,A,B,rows){
 const r=row(Q[0]===5?0:1),step=Q[0]===5?32n:1n,offs=Q[0]===5?[0n,16n]:[0n],first=[];
 for(const offset of offs){
  const F=(t,p)=>seed(r,offset+step*t,p)[0], k=String(rows[3]).length;
  let j=0;for(let m=rows[3];m>1n;m/=3n)j++;
  const key=[Q[0],offset,rows[2],rows[3]].join(),z3=PCache.get(key)??digitLift(F,3n,14,j,X0+S*rows[2]);PCache.set(key,z3);const [t3,h3]=z3;
  const c=(r.e+r.Odd*(offset+step*t3)),h=r.Odd*step*h3;
  const phases=[];
  for(const p of pr){
   if(27875n%p===0n||r.a%p===0n)continue;
   const key=[r.D,p].join(),u=UCache.get(key)??normOne(r.D,p).U;UCache.set(key,u);
   const z=mul(r.D,r.P,power(r.D,u,c,p),p),g=power(r.D,u,h,p);
   const sq=new Set(Array.from({length:Number(p)},(_,i)=>String(BigInt(i)**2n%p)));
   let Z=z,n=0,L=[],R=[],B=[];
   do{let x=md((r.t*Z[0]*Z[0]*inv(27875n**2n,p)-r.b)*inv(r.a,p),p);
    const [a,b]=forwardPair(x,p,Q[0]),v=ep(a,rows[0],p),w=ep(b,rows[1],p);const aa=sq.has(String(v)),bb=sq.has(String(w));if(aa)L.push(n);if(bb)R.push(n);if(aa&&bb)B.push(n);

    Z=mul(r.D,Z,g,p);if(++n>1000)throw 0;
   }while(Z.toString()!==z.toString());
   phases.push({p:Number(p),n,L,R,B});
  }
  RAW.push({Q:Q[1],kind:Q[0],offset:Number(offset),v:String(rows[2]),M:String(rows[3]),left:rows[0],right:rows[1],cap:rows[4],phases});first.push([]);
 }
 return first;
}
for(let i=0;i<W.length;i++){
 const A=R[i*2],B=R[2*i+1],Q=W[i],all=[];
 for(const [a,v,M] of A.menus)for(const [b,w,N] of B.menus){const x=BigInt(M),y=BigInt(N),g=x<y?x:y;if(md(BigInt(v)-BigInt(w),g))continue;
  const cap=Math.max(Q[3]-A.r+a.length,Q[4]-B.r+b.length);
  all.push([Q[5].slice(0,-A.r)+a,Q[6].slice(0,-B.r)+b,BigInt(x>y?v:w),x>y?x:y,cap]);
 }
 all.sort((x,y)=>x[4]-y[4]);const best=all[0][4],S=[];
 let keep=[],caps={},ledger={};for(const z of all){const q=merge(Q,A,B,z),k=z[4];caps[k]=(caps[k]??0)+1;if(q.some(x=>!x))keep.push([z[4],z[0],z[1],String(z[2]),String(z[3]),q]);for(const e of q)if(e)ledger[e[0]]=(ledger[e[0]]??0)+1;}
 out.push({v:Q[1],best,keep,available:all.length,caps,ledger});
}
return RAW;
})();
const P=R[0].phases.map(r=>r.p), gcd=(a,b)=>b?gcd(b,a%b):a;
function possible(Q,key){
 const n=Q.reduce((t,r)=>t*r.n/gcd(t,r.n),1);
 for(let j=0;j<n;j++)if(Q.every(r=>r[key].includes(j%r.n)))return true;
 return false;
}
const C=R.map(r=>r.phases.filter(z=>z.p===13||z.p===29))
 .filter(Q=>Q.every(x=>x.B.length)&&!possible(Q,"B"));
if(R.length!==1730||C.length!==49||C.filter(Q=>possible(Q,"L")&&possible(Q,"R")).length!==29)throw Error("phase census");
let b0=Infinity, winners=[],crossMax=0;
for(let m=1;m<256;m++){
 const ii=P.map((_,j)=>j).filter(j=>m>>j&1), B=ii.map(j=>P[j]);
 let extra=0,passed=0;
 for(const r of R){
  const Q=ii.map(j=>r.phases[j]);
  if(possible(Q,"B"))passed++;
  else if(Q.every(a=>a.B.length))extra++;
 }
 crossMax=Math.max(crossMax,extra);
 if(!passed){
  if(B.at(-1)!==31)throw Error("cap");
  if(B.length<b0){b0=B.length;winners=[];}
  if(B.length===b0)winners.push(B);
 }
}
if(crossMax!==49||JSON.stringify(winners)!=="[[7,11,17,29,31],[11,17,19,29,31]]")throw Error("bank");
```
