# Multiplier square probes clear all 1,177 ten-rank-blind marks in the small census

On the [200,000 actual one-short fold census](https://github.com/eliottcassidy2000/math/blob/b061504e143788ba850464833df439b4a80527a9/research/hardy_gilbreath_actual_hot_factor_blind_census_20261214.md), there are 1,177 earlier hot marks invisible to the padded full ten-neighbor factor window. [Consecutive Fermat probes](https://github.com/eliottcassidy2000/math/blob/28ddd142c7e34e92930aeafae9caab43af9f75e4/research/gilbreath_actual_hot_rough_marks_fermat_square_certificates_20261214.md) clear 556 in 32 tests. With the standard multiplier family from [Hart's one-line factoring paper](https://wrap.warwick.ac.uk/id/eprint/54707/), 32 tests clear **1,166**, and 54 clear **all 1,177**. The schedule k=480,960,1440,… is fixed without reference to the launch, its folds, or its trial factorization.

For one multiplier k set a=ceil(sqrt(kn)); if a²−kn=b², calculate gcd(n,a−b) and gcd(n,a+b), accepting only a proper divisor. The identity (a−b)(a+b)=kn gives the witness. Splitting kn rather than n lets multiplier factors bring an unbalanced split closer to the square-root seam. For a semiprime n=qr and a proposed split (uq,vr) with uv=k, that split is seen at the first test precisely if uq and vr have the same parity and their midpoint m satisfies m−1<sqrt(kn)≤m. The gcd filter still matters if one side absorbs both prime factors or if the split only factors k.

## Exact finite comparison

Each entry is (ten-rank blind certified, all hot certified). The x-axis counts attempted square-root difference probes, **not wall-clock operations**; the multiplier test also uses a gcd on a square hit.

| Probes | Parity-aware ordinary Fermat | Plain multiplier k=1,2,… | Hart k=480,960,… |
|---:|---:|---:|---:|
| 1 | 116 / 945 | 89 / 665 | 171 / 1,718 |
| 4 | 224 / 1,780 | 189 / 1,420 | 505 / 4,562 |
| 8 | 312 / 2,458 | 435 / 3,217 | 774 / 6,704 |
| 16 | 425 / 3,273 | 779 / 5,096 | 1,051 / 8,811 |
| 32 | 556 / 4,091 | 1,019 / 6,609 | 1,166 / 10,404 |
| 64 | 735 / 4,990 | 1,163 / 7,669 | 1,177 / 11,339 |

Exactly two of the blind marks first pass at step 54. One is 101,357=79·1283 at trial half-gap 5 after 101,347. The multiplier 25,920 gives a=51,256 and b=64. Although the original factor ratio is highly unbalanced, the split of the multiplied number is 51,192×51,320.

The census uses the earlier paper's convention and padding; these are not counts from the 64-million or 100-million scans. In this range every computation is exact in the integer-safe range. Failure to find a factor after a finite number of tests yields no primality conclusion. This complements rather than replaces the missing full-reserve argument.

## Replay

~~~js
function cert(n,parity=false){let m=Math.ceil(Math.sqrt(n));if(parity&&(m&1)!==(n%4===1?1:0))m++;
 let b=Math.floor(Math.sqrt(m*m-n));return b*b===m*m-n&&m-b>1?[m-b,m+b]:null;}
function stats(a){const z={n:a.length,basic:0,parity:0,semiprime:0,squares:0};
 for(const x of a){z.basic+=Number(!!cert(x.n));z.parity+=Number(!!cert(x.n,true));z.semiprime+=+(x.n===x.l*x.o&&x.r===x.o);z.squares+=+(x.l===x.o);}
 return z;}
function scan(N){
const M=N+4000, sp=new Uint32Array(M+1),p=[];
for(let i=2;i<=M;i++){if(!sp[i]){sp[i]=i;p.push(i);if(i*i<=M)for(let j=i*i;j<=M;j+=i)if(!sp[j])sp[j]=i;}}
const edge=new Uint16Array(p.length), tmp=new Uint16Array(p.length);let prev=edge,next=tmp,len=0,best=-1,rec=[],hit=0,eligible=0,rank10=0,all=[],blind=[];
for(let i=2;i+1<p.length&&p[i]<=N;i++){
const P=p[i],D=(p[i+1]-P)/2;
next[0]=(P-p[i-1])/2;let c=next[0]>1?0:-1;
for(let j=0;j<len;j++){let x=Math.abs(next[j]-prev[j]);next[j+1]=x;if(x>1)c=j+1;}
len++;[prev,next]=[next,prev];let R=0,S=0;
for(let j=0;j<=c;j++){const x=prev[j];R=Math.max(x,R-x);S+=x;}
if(R<2||D<=1)continue;
let F=a=>{for(let j=0;j<=c;j++)a=Math.abs(a-prev[j]);return a};
const h=F(D);if(h>=R)continue;eligible++;
for(let a=1;a<D;a++){
 const f=F(a);if(f<R)continue;
 hit++; const n=P+2*a,q=sp[n];if(q===n)throw Error('interior prime'); let item={n,l:q,o:n/q,r:sp[n/q],P,a};all.push(item);
 let lo=0, hi=Math.min(i-1,p.length-i-1);
 const clear=K=>p[i-K]>n-2*q&&p[i+K]+2*(D-1)<n+2*q;
 if(!clear(0))continue;
 while(lo<hi){let m=(lo+hi+1)>>1;if(clear(m))lo=m;else hi=m-1;}
 if(lo>=10){rank10++;blind.push(item);}
 if(lo>best){best=lo;rec.push({P,Q:p[i+1],a,n,q,b:n/q,R,S,h,f,K:lo,left:p[i-lo],right:p[i+lo],pad:2*(D-1),prefix:[...prev.slice(0,c+1)],neighborLeft:p[i-lo-1],neighborRight:p[i+lo+1]});}
}}
return {eligible,hit,rank10,rec,all,blind};
}
const t=scan(200000), b=t.rec.at(-1);
if(t.eligible!==11806||t.hit!==12094||t.rank10!==1177||b.K!==71||b.n!==197881)throw Error('census');


const gcd=(a,b)=>b?gcd(b,a%b):a;
function hart(n,k){
 const m=k*n,a=Math.ceil(Math.sqrt(m)),d=a*a-m,b=Math.floor(Math.sqrt(d));
 if(b*b!==d)return false;
 const g=gcd(n,a-b),h=gcd(n,a+b);return (g>1&&g<n)||(h>1&&h<n);
}
function probe(n,j){
 let a=Math.ceil(Math.sqrt(n));if((a&1)!==(n%4===1?1:0))a++;a+=2*j;
 const d=a*a-n,b=Math.floor(Math.sqrt(d));return b*b===d&&a-b>1;
}
const families=[
 ["F",j=>[0,j]],
 ["plain",j=>[1,j+1]],
 ["480",j=>[1,480*(j+1)]],
 ["hybrid",j=>j%2?[1,480*((j+1)/2)]:[0,j/2]],
];
const tab=[];
for(const [name,idx] of families){const row=d=>d.map(({n})=>{for(let i=0;i<64;i++){const [b,j]=idx(i);if((b?hart:probe)(n,j))return i+1;}return 65;});const b=row(t.blind),a=row(t.all);tab.push([name,[1,2,4,8,16,32,64].map(k=>[b.filter(j=>j<=k).length,a.filter(j=>j<=k).length])]);}
if(tab[0][1][5].join()!=="556,4091"||tab[2][1][5].join()!=="1166,10404"||
   tab[2][1][6].join()!=="1177,11339")throw Error("census");
const v2=t.blind.map(x=>{for(let k=1;k<=64;k++)if(hart(x.n,480*k))return {k,x};return {k:65,x};});
const late=v2.filter(x=>x.k>=54);
if(late.length!==2||late.some(x=>x.k!==54)||!late.some(x=>x.x.n===101357))throw Error("last witness");
console.log(tab,late);
~~~
