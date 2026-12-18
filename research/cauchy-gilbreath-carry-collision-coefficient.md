# Cap-291 carry collisions: exact census and conditional coefficient

Let K(m) count false factors in the [unsigned one-prime dilation product](https://github.com/eliottcassidy2000/math/blob/c12f1f4c62bdbdc59043842f3818c64faa711ff8/research/hardy-gilbreath-unsigned-hub-capacity-mean-rounding-tax.md). The first depth with K≥2 is **305**, with primes 10589 and 10631. The first depth with K≥8 is **1054**. Through 100,000 there are exactly 19,146 depths with K=2, 6,801 with K=3, and four with K=8. There are 511,029 pairs of carry classes whose common-depth prime patterns are admissible.

**Conditional on Hardy–Littlewood for pairs of affine prime forms**, the number of depths m≤X with K(m)≥2 is asymptotic to **53.294907… X/(log X)²**. The unconditional statements are the finite census and the O(X/(log X)²) upper bound. Neither asserts an actual prime run or synchronization of multiple prime guards.

## Name the shared depth before counting

Write M=10010. In the [signed carry rule](https://github.com/eliottcassidy2000/math/blob/ad313009ea922144b1802861707dc13112310212/research/weil-gilbreath-widest-gap-exact-one-return-rounding.md), an active residue class p≡r mod M, 0<r<M, with marked largest slope d, contributes a false factor exactly at m=floor(dp/M). Thus its events are m=b+dt, p=r+Mt, t≥1, b=floor(dr/M). A pair of depth progressions intersects iff gcd(d₁,d₂) divides b₂−b₁. Parametrize the intersection by depth step L=lcm(d₁,d₂); the two corresponding prime forms are A+s₁u and B+s₂u, sᵢ=ML/dᵢ.

A form with nontrivial intercept–slope gcd cannot give an event prime: every divisor of its slope divides M or L/dᵢ≤932, and event primes are >M. Of 1,027,461 pairs, 396,274 have disjoint depths and 120,158 fail primitivity. No remaining pair has coincident roots. Therefore all the 511,029 other pairs are admissible: both forms stay odd, and each odd prime sees at most two forbidden residues.

## Compute the second-order constant

At odd ℓ the correction to the ordinary twin-prime Euler factor is (ℓ−νℓ)/(ℓ−2), where νℓ counts roots of the two prime forms. It is nontrivial only at divisors of s₁s₂(A·s₂−B·s₁). There νℓ=0 if ℓ divides both slopes and νℓ=1 otherwise. The factor at 2 is two. Thus the conditional coefficient is
```
2 C2 * sum_admissible_pairs (1/L) product_exceptional_odd_primes (ℓ−νℓ)/(ℓ−2).
```
Here C2 is the ordinary twin-prime constant without its leading factor two. The finite sum is approximately 40.36503303376. Exact termwise truncations at 10¹² add to 40,365,032,778,517, with truncation error less than 511,029 before division by 10¹². The [fixed-tuple upper-bound sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) gives O(X/log²X) for all pairs and O(X/log³X) for all triples: any triple that survives primitivity on the common progression has distinct roots, since coincidence would already persist in a pair. The difference between counting pairs and counting depths with K≥2 is bounded by a constant times the triple count. This justifies the conditional coefficient for depths rather than multiplicity.

The archive's [sparse-occupancy method](https://github.com/eliottcassidy2000/math/commit/50539f3c09859efc552ff8f149eee5f6bb131afd) motivates separating occupancy from multiplicity; [physical-block overlap](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md) motivates keeping the named depth; and the [row-index sieve](https://github.com/eliottcassidy2000/math/blob/319d400bf4be8706c3430c9909439661bbc04080/research/erdos_straus_full_prefix_complete_m4_and_density_20261214.md) motivates taking prime hits only after exact progression admission.

## Replay (JavaScript)

```js
function shortest(a,b,H,x0,ps){
 const d=Math.floor((H-b-x0)/a)+1,W=ps.reduce((n,p)=>n*p),N=d*W,ok=new Uint8Array(W);
 const m=(z)=>(z%W+W)%W;for(let r=0;r<W;r++)ok[r]=ps.every(p=>r%p);
 // Solve one parity chart; reversed, negated visits give the twin chart.
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let j=0;j<d;j++)for(let r=0;r<W;r++){
  const x=x0+a*j,e=j%2;if(!ok[m(r-2*x)]||!ok[m(r+2*b*e)]||!ok[m(r+2*x+2*b)])continue;
  for(const k of [j-1,j+1])if(k>=0&&k<d){
   const y=x0+a*k,z=m(r+2*(x+y)+2*b),ee=k%2;
   if(!ok[m(z-2*y)]||!ok[m(z+2*b*ee)]||!ok[m(z+2*y+2*b)])continue;
   const s=j*W+r,t=k*W+z;A[s].push(t);B[t].push(s);
  }
 }
 const order=[],seen=new Uint8Array(N);
 function forest(s){seen[s]=1;for(const u of A[s])if(!seen[u])forest(u);order.push(s);}
 for(let s=0;s<N;s++)if(!seen[s])forest(s);
 const label=new Int32Array(N).fill(-1),comps=[];
 for(let i=order.length-1;i>=0;i--){const s=order[i];if(label[s]>=0)continue;const stack=[s];label[s]=comps.length;for(const u of stack)for(const v of B[u])if(label[v]<0){label[v]=comps.length;stack.push(v);}comps.push(stack);}
 let best=1e9,cert=null,starts=0;const stamp=new Uint32Array(N),dist=new Uint16Array(N),pre=new Int32Array(N),Q=new Int32Array(N);
 for(const C of comps)if(C.length>1)for(const s of C){starts++;
  let qh=0,qt=0;Q[qt++]=s;stamp[s]=starts;dist[s]=0;
  while(qh<qt){const u=Q[qh++],D=dist[u]+1;if(D>=best)break;
   for(const v of A[u])if(label[u]===label[v]){
    if(v===s){best=D;cert=[];let x=u;while(x!==s){cert.push(x);x=pre[x];}cert.push(s);cert.reverse();break;}
    if(stamp[v]!==starts){stamp[v]=starts;dist[v]=D;pre[v]=u;Q[qt++]=v;}
   }
  }
 }
 const j=cert?.map(n=>Math.floor(n/W)),x=j?.map(j=>x0+a*j);
 const gaps=x?.flatMap((y,i)=>j[i]%2?[y+b,y]:[y,y+b]);
 return {d,W,starts,A,all:comps,comps:comps.filter(c=>c.length>1).map(x=>x.length),best:cert?best:null,startsAt:cert?.[0],gaps,advance:gaps?.reduce((s,h)=>s+2*h,0)};
}
const {A,all:components,W}=shortest(15,162,291,9,[7,11,13]);
const C=new Set(components.find(c=>c.length>1)),r=5092,x=u=>9+15*Math.floor(u/W),e=u=>Math.floor(u/W)%2;
const words=[];function go(u,S){for(const t of A[u])if(C.has(t)){if(t===r)words.push(S.slice());else go(t,[...S,t]);}}go(r,[r]);
const marks=words[0].filter(t=>words.every(w=>w.includes(t)));
const blocks=[];
for(let i=0;i<marks.length;i++){
 const choices=new Set;let base=0;
 for(const w of words){
  const l=w.indexOf(marks[i]),h=i+1<marks.length?w.indexOf(marks[i+1]):w.length;
  base=w.slice(0,l).reduce((n,u)=>n+4*x(u)+324,0);choices.add(w.slice(l,h).join(","));
 }
 blocks.push([...choices].map(q=>{let P=base;const O=[P];for(const n of q.split(",").map(Number)){
   O.push(P+2*(x(n)+162*e(n)));P+=4*x(n)+324;O.push(P);
 }return O;}));
}
if(words.length!==108||marks.length!==69||blocks.filter(B=>B.length>1).map(B=>B.length).join()!=="3,3,2,2,3")throw Error("factor");
const M=10010,com=[...new Set(blocks.flatMap(B=>B[0].filter(o=>B.every(C=>C.includes(o)))))].map(o=>o/6);
const gcd=(a,b)=>b?gcd(b,a%b):a;

const inv=(a,n)=>{if(n===1)return 0;let [r,s,x,y]=[a,n,1,0];while(s){const q=Math.floor(r/s);[r,s,x,y]=[s,r%s,y,x-q*y]}return(x%n+n)%n;};
const cat=[];
for(let a=1;a<M;a++)if(gcd(a,M)===1){
 const X=com.map(o=>[o===M?M:a*o%M,o]).sort((a,b)=>a[0]-b[0]);
 const ds=X.slice(1).map(([u,o],i)=>[u-X[i][0],o-X[i][1]]),d=Math.max(...ds.map(z=>z[0]));
 if(ds.some(([x,y])=>x===d&&y<0)){const r=inv(a,M);cat.push({a,d,r,b:Math.floor(d*r/M)});}
}


let n=[0,0,0,0], one=[],mu=0, lo=Infinity,hi=0,exact=0n;
const cache=new Map(),small=[];for(let p=2;p<6000;p++)if(small.every(q=>q*q>p||p%q))small.push(p);
function fac(z){if(cache.has(z))return cache.get(z);const init=z,F=[];for(const p of small){if(p*p>z)break;if(z%p===0){F.push(p);while(z%p===0)z/=p;}}if(z>1)F.push(z);cache.set(init,F);return F;}

for(let i=0;i<cat.length;i++)for(let j=i+1;j<cat.length;j++){
 const u=cat[i],v=cat[j],g=gcd(u.d,v.d),k=v.b-u.b;
 if(k%g){n[0]++;continue;}
 const q=v.d/g,w=u.d/g,t=(inv(w,q)*(k/g)%q+q)%q,z=(u.d*t-k)/v.d;
 const p=u.r+M*t,r=v.r+M*z;
 if(gcd(Math.abs(p),M*q)>1||gcd(Math.abs(r),M*w)>1){n[1]++;continue;}
 if(p*w===r*q){n[2]++;continue;}
 n[3]++;
 const s1=M*q,s2=M*w,D=Math.abs(p*w-r*q);let weight=1,top=1n,bot=BigInt(u.d*q);for(const l of new Set([...fac(s1),...fac(s2),...fac(D)]))if(l>2){let nu=(s1%l===0&&s2%l===0)?0:1;weight*=(l-nu)/(l-2);top*=BigInt(l-nu);bot*=BigInt(l-2);}mu+=weight/(u.d*q);exact+=1000000000000n*top/bot;lo=Math.min(lo,D);hi=Math.max(hi,D);if(one.length<3)one.push([u,v,p,r,M*q,M*w]);
}
if(n.join()!=="396274,120158,0,511029"||exact!==40365032778517n)throw Error("pair census");const X=100000,P=Math.ceil((X+1)*M/Math.min(...cat.map(x=>x.d))),sieve=new Uint8Array(P+1);
for(let p=2;p*p<=P;p++)if(!sieve[p])for(let q=p*p;q<=P;q+=p)sieve[q]=1;
const D=Array.from({length:X+1},()=>[]);
for(const u of cat)for(let t=1;u.d*t+u.b<=X;t++)if(!sieve[u.r+M*t])D[u.d*t+u.b].push(u.r+M*t);
const hist={},firstBy={};D.forEach((A,i)=>{hist[A.length]=(hist[A.length]??0)+1;if(!firstBy[A.length])firstBy[A.length]=[i,A];});if(D.findIndex(A=>A.length>=2)!==305||D.findIndex(A=>A.length>=8)!==1054||hist[2]!==19146||hist[3]!==6801||hist[8]!==4||Math.max(...D.map(A=>A.length))!==8)throw Error("depth census");
```
