# The four minimum-modulus stride-eight classes fail for a billion periods

The [minimum-modulus certificate](https://github.com/eliottcassidy2000/math/blob/0f5efcf423f585a745624133b199d2d2c885a861/research/gilbreath-stride-eight-extremal-templates-minimum-crt-modulus.md) for the 25-mark, no-full-jump endpoint uses modulus M=648,412,064,590,290, with extra guards 29,31,53,61 beyond the odd primes through 23. The complete solution set consists of **four start classes**, two per template. Neither pair has any intersection with the [46 through-43 classes](https://github.com/eliottcassidy2000/math/blob/a8ad559419f56cd223f98fe22148d5015f704660/research/gilbreath-stride-eight-sharp-43-guard-residue-classes-no-prime-through-million-periods.md): already their residues differ on the shared prime set through 31.

| Start modulo M | Largest first rejecting prime, j=0,…,999999999 |
|---:|---:|
| 183025475070481 | 3361 |
| 234204019801517 | 2927 |
| 414208044788581 | 10753 |
| 465386589519617 | 3767 |

Every start a+jM in these four families below **648,412,064,590,290,000,000,000** has a proper prime divisor on at least one marked address. The worst first guard 10753 occurs at j=600465470 for a=414208044788581 (marked half-offset 14). This proves a compositeness bound for the globally cheapest certificates, **not** an exclusion of arbitrary 25-mark records at that height.

**Method.** Enumerate all prime-safe CRT vectors covering the holes, expanding unused primes and deduplicating. For each certificate and each additional prime p∤M, every marked half-offset h removes index j≡−(a+2h)M⁻¹ mod p. The first four new primes are 37,41,43,47. Their product 3,065,857 leaves exactly 170,544 live indices per full period, on all four classes. Scan those live indices only; increasing additional primes gives the exact first guard. The residue arithmetic is exact although the original integers exceed JavaScript's safe number limit: a and M use BigInt, and the reduced arithmetic and index scan stay far below that limit.

**Replay.** The exact-cover routine is the same branch certificate as in the [full-count result](https://github.com/eliottcassidy2000/math/blob/3bf435cb0ea0542f6d0e76a2bd718874e0bb0e9d/research/gilbreath-stride-eight-exact-crt-certificate-density.md); the compressed scan below uses a four-prime index phase.

```js
function prime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}
const gcd=(a,b)=>b?gcd(b,a%b):a, primes=Array.from({length:130},(_,i)=>i).filter(x=>x>=3&&prime(x));
function templates(n,near){
 const M=new Map();
 for(let a=0;a<105;a++){
  const A=Array.from({length:n},(_,j)=>[0,1,2].filter(e=>gcd(a+8*j+2*e,105)===1));if(A.some(x=>!x.length))continue;
  function go(w){let j=w.length;if(j<n){for(const e of A[j])if(!near||!j||Math.abs(e-w[j-1])<=1)go([...w,e]);return;}
   const x=w.map((e,i)=>4*i+e-w[0]);if(primes.every(p=>new Set(x.map(z=>z%p)).size<p))M.set(x.join(),x);}
  go([]);
 }
 return [...M.values()];
}
function exact(x,P){
 const H=Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>!x.includes(i)), bit=H.map((_,i)=>1n<<BigInt(i)),bank=H.map(()=>[]),allow=[];
 for(let i=0;i<P.length;i++){let p=P[i],occ=new Set(x.map(h=>h%p)), cover=Array(p).fill(0n);allow.push(Array.from({length:p},(_,j)=>j).filter(j=>!occ.has(j)));H.forEach((h,j)=>{if(!occ.has(h%p))cover[h%p]|=bit[j];});H.forEach((h,j)=>{if(cover[h%p])bank[j].push([i,h%p,cover[h%p]]);});}
 const partial=new Set(),A=Array(P.length).fill(-1),dead=new Set();
 function go(M,B){if(!M){partial.add(A.join());return true;}let best=null,k=M.toString(32)+":"+B;if(dead.has(k))return false;
 for(let j=0;j<H.length;j++)if(M&bit[j]){let q=bank[j].filter(([i])=>!(B>>i&1));if(!q.length){dead.add(k);return false;}if(!best||q.length<best.length)best=q;if(q.length===1)break;}
 let possible=false;for(let [i,r,m] of best){A[i]=r;if(go(M&~m,B|(1<<i)))possible=true;A[i]=-1;}if(!possible)dead.add(k);return possible;}
 go((1n<<BigInt(H.length))-1n,0);
 const out=new Set();function fill(A,i){if(i===A.length){out.add(A.join());return;}if(A[i]>=0){fill(A,i+1);return;}for(let r of allow[i]){A[i]=r;fill(A,i+1);}A[i]=-1;}
 for(let a of partial)fill(a.split(",").map(Number),0);return [...out];
}
function crt(P,word){let a=1n,M=2n;word.split(",").map(Number).forEach((r,i)=>{let p=BigInt(P[i]);while((a+2n*BigInt(r))%p!==0n)a+=M;M*=p;});return a;}
const P=[3,5,7,11,13,17,19,23,29,31,53,61], Q=primes.filter(p=>p<=43);
const M=648412064590290n,N=1000000000,short=templates(25,true);
const R=short.flatMap(x=>exact(x,Q).map(w=>w.split(",").slice(0,10).join()));
const cases=short.flatMap(x=>exact(x,P).map(w=>[crt(P,w),x,w]));
if(cases.length!==4||cases.some(([,x,w])=>R.includes(w.split(",").slice(0,10).join())))
 throw Error("class count or overlap");
cases.sort((a,b)=>a[0]<b[0]?-1:1);
const sieve=Array.from({length:10754},(_,i)=>i).filter(p=>prime(p)&&M%BigInt(p)!==0n);
function scan(a,x){
 const tab=sieve.map(p=>{
  const z=BigInt(p),u=Number(a%z),v=Number(M%z),m=new Uint8Array(p);
  let inv=1;while(inv*v%p!==1)inv++;
  for(const h of x)m[(p-(u+2*h)%p)*inv%p]=1;
  return m;
 });
 const L=sieve.slice(0,4).reduce((a,b)=>a*b,1), live=[];
 for(let i=0;i<L;i++)if(tab.slice(0,4).every((m,k)=>!m[i%sieve[k]]))live.push(i);
 if(L!==3065857||live.length!==170544)throw Error("index phase");
 let q=0;
 for(let base=0;base<N;base+=L)for(const i of live){
  const j=base+i;if(j>=N)break;
  let k=4;while(k<sieve.length&&!tab[k][j%sieve[k]])k++;
  if(k===sieve.length)throw Error(["survivor",String(a),j]);
  q=Math.max(q,sieve[k]);
 }
 return q;
}
if(cases.map(([a,x])=>String(a)+":"+scan(a,x)).join(";")!==
 "183025475070481:3361;234204019801517:2927;414208044788581:10753;465386589519617:3767")
 throw Error("first-guard maximum");
```
