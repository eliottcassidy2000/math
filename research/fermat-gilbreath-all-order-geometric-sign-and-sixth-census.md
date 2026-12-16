# The 39-site interaction product changes sign by order, not by vote

The [quartet and fifth-order sign census](https://github.com/eliottcassidy2000/math/blob/eb6a859603ee46d82557327cc22239c69f42d486/research/gilbreath-cap83-all-order-collision-parity-and-quartet-census.md) studies each named subset of the leading cap-83 row. There are two different next questions: the sign at each named subset and the sign of the product over *all* subsets of a given size. They need different information and need not agree.

**Named sixth-order census.** Of 3,262,623 sextuples, 1,182,856 are above one and 2,079,767 below; none tie and every sign is permanent after 2011 under any finite selection of later clean primes. In contrast with orders four and five, **32** positive sextuples incur a negative two-pair merger term. For example {2,15,50,104,159,207} has one merger apiece at 89, 103 and 109, and two at 157. Here the three positive terms overcome the negative repeated-bucket term. The replay uses integer fixed-point log intervals, not floating sign decisions.

**Aggregate across sizes.** For each k let L_k=Σ log I(S), summing over all k-site sets. Equivalently this is the log of the product of the pure interactions, whose sign is also the sign of the geometric-mean log. At cap 2011 (and all later clean selections), the signs are:

| k | sign of L_k |
|---|---|
| 2–5 | − |
| 6–10 | + |
| 11–16 | − |
| 17–22 | + |
| 23–28 | − |
| 29–39 | + |

In particular at order six the **majority of named sets are negative but the geometric-mean log is positive**. Neither pooled read substitutes for the other.

## Compute the aggregate without enumerating any named subsets

For a prime q with a=q−|E mod q| allowed classes, ignore the protected sites: any set including one contributes zero at that prime. For each legal occupied bucket of size s, multiply

    1 + y[(1+x)^s−1].

Then the coefficient of x^k y^b counts subsets of size k meeting b legal buckets. By the source Möbius rule their local log interaction is (−1)^(k−b) Δ^b log(1−j/a) evaluated at j=0. Weight the coefficients by that exact scalar and add primes. This computes every order from just bucket **sizes**, even if each prime arbitrarily relabels its sites. The named signs are not invariant under such independent relabelings. This is the precise point at which it is safe to discard addresses for the aggregate, but not for the census.

For rigorous logs use the positive Stirling series
    −Δ^b log(1−j/a)|_(j=0) = Σ_(n≥b) b! S(n,b)/(n a^n).
Its terms satisfy b! S(n,b) ≤ b^n; in this row b/a≤1/2. Truncating after n=235 leaves a tail less than 2^(−235)/236; with scale 10^55 this is less than one integer unit. The replay adds one unit per truncated term and one for the tail. Beyond cap M=2011 the decay in each k-site log is at most (k−2)!/(M−11−k)^(k−1), by integrating the derivative bound. For the aggregate multiply this by binom(39,k). Every positive aggregate survives the entire bound; negative ones only decrease. For the individual sextuples, the independent interval method is 2·atanh((v−u)/(v+u)) for the exact local factor u/v<1, with four odd terms and a geometric upper bound on the remainder. Fixed-point sums are checked to stay within exactly represented integers.

Both are conditional CRT-wheel calculations, not estimates of actual prime occurrence or proofs of Gilbreath's conjecture.

### All-order aggregate replay
```js
const E=[0,30,62,99,137,167,215,245,275,305,335],N=69797929287393764063439298823113n;
const P=[];for(let q=2;q<=2011;q++)if(P.every(p=>p*p>q||q%p))P.push(q);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&P.filter(q=>q<=83).every(q=>(N+BigInt(2*x))%BigInt(q)));
const K=39,S=10n**55n,J=235;
if(R.length!==K||S>=(2n**235n)*236n)throw Error("fixed point bound");
const st=Array.from({length:J+1},()=>Array(K+1).fill(0n));st[0][0]=1n;
for(let n=1;n<=J;n++)for(let k=1;k<=Math.min(n,K);k++)st[n][k]=BigInt(k)*(st[n-1][k]+st[n-1][k-1]);
const totals=Array(K+1).fill(0n),errs=Array(K+1).fill(0n);
for(const q of P.filter(q=>q>83)){
 const e=new Set(E.map(x=>x%q)),bucket=new Map(),a=q-e.size;
 if(2*K>a)throw Error("series tail");
 for(const x of R)if(!e.has(x%q))bucket.set(x%q,(bucket.get(x%q)||0)+1);
 const dp=Array.from({length:K+1},()=>Array(K+1).fill(0n));dp[0][0]=1n;let n=0;
 for(const z of bucket.values()){
  if(z>2)throw Error("unexpected bucket");
  for(let k=n;k>=0;k--)for(let b=0;b<=k;b++){const v=dp[k][b];if(!v)continue;
    dp[k+1][b+1]+=v*BigInt(z);if(z===2)dp[k+2][b+1]+=v;
  }n+=z;
 }
 const m=Array(K+1).fill(0n);let A=1n;
 for(let j=1;j<=J;j++){A*=BigInt(a);for(let k=1;k<=Math.min(j,K);k++)m[k]+=S*st[j][k]/(A*BigInt(j));}
 for(let k=2;k<=n;k++)for(let b=1;b<=k;b++)if(dp[k][b]){
   totals[k]+=dp[k][b]*m[b]*((k-b)%2?1n:-1n);errs[k]+=dp[k][b]*BigInt(J+1);
 }
}
const sig=[];let choose=39n,fact=1n;
for(let k=2;k<=K;k++){
 choose=choose*BigInt(40-k)/BigInt(k);if(k>3)fact*=BigInt(k-2);
 const v=totals[k],d=BigInt(2000-k)**BigInt(k-1);
 const bound=(S*choose*fact+d-1n)/d;
 if(v>errs[k]+bound)sig.push("+");else if(v< -errs[k])sig.push("-");else throw Error("uncertain "+k);
}
if(sig.join("")!=="----+++++------++++++------+++++++++++")throw Error("sign windows");
console.log(sig.join(""));
```

### Named sixth-order replay
```js
const E=[0,30,62,99,137,167,215,245,275,305,335],N=69797929287393764063439298823113n;
const P=[];for(let q=2;q<=10000;q++)if(P.every(p=>p*p>q||q%p))P.push(q);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&P.filter(q=>q<=83).every(q=>(N+BigInt(2*x))%BigInt(q)));
const S=10n**20n,B=Number(S);
const C=(n,j)=>{let a=1n;for(let i=1;i<=j;i++)a=a*BigInt(n+1-i)/BigInt(i);return a;};
function mag(a,r){
 let u=1n,v=1n;
 for(let j=0;j<=r;j++){const z=(BigInt(a)-BigInt(j))**C(r,j);if((r-j)%2)v*=z;else u*=z;}
 if(u>=v)throw Error("finite difference");
 const n=v-u,d=v+u;if(n*100n>=d)throw Error("log convergence");
 // Four odd terms of 2·atanh((v-u)/(v+u)), rounded down.
 let f=0n;for(let j=0;j<4;j++){const k=BigInt(2*j+1);f+=2n*S*n**k/(k*d**k);}
 const dn=9n*d**7n*(d*d-n*n);
 const e= (2n*S*n**9n+dn-1n)/dn;
 if(e>1n)throw Error("increase precision");
 return Number(f);
}
const low=i=>i<32?(1<<i):0,high=i=>i>=32?(1<<(i-32)):0;
function run(k){
 let free=0,A=[];
 for(const q of P.filter(q=>q>83&&q<=2011)){
  const e=new Set(E.map(x=>x%q)),m=new Map();let L=0,H=0;
  R.forEach((x,i)=>{if(e.has(x%q)){L|=low(i);H|=high(i);}else{const z=x%q;(m.get(z)??(m.set(z,[]),m.get(z))).push(i);}});
  const G=[...m.values()];if(G.some(g=>g.length>2))throw Error("triplet");
  const D=G.filter(g=>g.length===2).map(([i,j])=>[low(i)|low(j),high(i)|high(j)]);
  if(L||H||D.length){const z=Array.from({length:1+(k>>1)},(_,t)=>mag(q-e.size,k-t)*(t%2?1:-1));
   A.push({L,H,D,z});}else free-=mag(q-e.size,k);
 }
 if(BigInt(Math.abs(free))+A.reduce((s,x)=>s+BigInt(Math.max(...x.z.map(Math.abs))),0n)>BigInt(Number.MAX_SAFE_INTEGER))throw Error("static integer bound");
 const nt=P.filter(q=>q>83&&q<=2011).length, error=5*nt;
 let fact=1;for(let x=2;x<=k-2;x++)fact*=x;
 const bound=q=>Number((S*BigInt(fact)+BigInt(q-11-k)**BigInt(k-1)-1n)/(BigInt(q-11-k)**BigInt(k-1)));
 let total=0,pos=0,neg=0,perm=0,contested=[],prof={};
 const J=[];
 function dfs(i,L,H){
  if(J.length<k){for(let j=i;j<=R.length-(k-J.length);j++){J.push(j);dfs(j+1,L|low(j),H|high(j));J.pop();}return;}
  total++;let v=free,credits=0,debits=0;
  for(const x of A)if(!(L&x.L)&&!(H&x.H)){let t=0;for(const [l,h]of x.D)if((L&l)===l&&(H&h)===h)t++;v+=x.z[t];if(t%2)credits++;else if(t)debits++;}
  if(!Number.isSafeInteger(v))throw Error("overflow");
  if(v>error){pos++;if(v>error+bound(2011))perm++;else contested.push([v,J.map(i=>R[i])]);}
  else if(v<-error)neg++;else contested.push([v,J.map(i=>R[i])]);
  if(debits){let key=credits+","+debits;const p=prof[key]??= [0,0];p[0]++;if(v>error)p[1]++;}
 }
 dfs(0,0,0);
 const tail=P.filter(q=>q>2011);const end=[];
 let v=0,n=0;for(const q of tail){v+=mag(q-11,k);n++;for(const x of contested){
  if(x.length>2)continue;
  if(x[0]-v < -error-5*n)x.push(-q);
  else if(x[0]-v>error+5*n+bound(q))x.push(q);
 }}
 return {k,total,pos,neg,perm,contested,prof};
}
const ans=run(6);
if([ans.total,ans.pos,ans.neg,ans.perm,ans.contested.length].join()!=="3262623,1182856,2079767,1182856,0"||
  Object.values(ans.prof).reduce((s,x)=>s+x[1],0)!==32)throw Error("sixth-order census");
```
