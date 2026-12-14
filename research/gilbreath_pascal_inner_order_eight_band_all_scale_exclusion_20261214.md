# The first inner order-eight Smith band is absent at integer radii

Use the [inner-disk transpose-sum reduction](https://github.com/eliottcassidy2000/math/blob/5bd2703a960c7b007fd2e206fd06feb589584e75/research/fermat_pascal_mobius_disk_angle_and_young_odd_torsion_20261214.md). Put q=2^n, p=2q and D=R²−5q². For n≥13 the early part 0<D≤160q has a first and only Schur Smith factor 8 on the window

    144q+1621 ≤ D ≤ 144q+1733.

But **no integer radius lands in that window** for n≥13. This is a statement about an early inner band, not the absence of order-eight torsion in the whole disk or a prime sign theorem.

## Geometry and exact matrix step

The entries of E admit individual contacts at D=2qm+j²+k²+1, for m=j+2k and j&k=0. In the stated band all relevant m<80 and j²+k²≤79², so for q≥8192 the order is lexicographic in (m,j²+k²). At each threshold add the entry and its transpose. After any row with a single unit entry, eliminate that row and its pivot column by integer operations; this changes the Smith list only by a unit, and leaves remaining entries unchanged. Integer Euclidean elimination on the remaining rectangle enumerates all 523 matrices. The factor 8 first enters at the (72,1620) contact and exits at (72,1733); both are exact integer computations.

## The wheel leaves five Pell constants

An integral R in the window would have R²=5q²+144q+c for 1621≤c≤1733. First c must be a square mod 64. For c=1681=41², (R−41)(R+41)=q(5q+144). For n≥13 the product has valuation n+4; the two even factors differ by 82, so one has valuation 1 and the other n+3. Thus R≡±41 mod 8q, contradicted by R lying near √5 q. The included odd-prime wheel then leaves exactly c=1633,1649,1664,1700,1721. In each row it leaves just one phase modulo 8,288,280. Four of these rows have small integer solutions (n,R)=(6,177),(3,56),(0,43),(5,107), respectively for c=1633,1664,1700,1721; all are outside the stated dyadic regime. The remaining c=1649 has the rational shadow (q,R)=(1/2,83/2). The phase wheel is a finite filter, not the final exclusion just below.

## Bound the Pell orbit and lift it

Write X=5q+72, K=5c−5184, so X²−5R²=−K. Follow [Hardy's earlier factor-four band proof](https://github.com/eliottcassidy2000/math/blob/d0575f923a3626ae1b4ae64edfaba9052083ee78/research/hardy_gilbreath_inner_disk_dyadic_pell_band_excluded_all_scales_20261214.md), allowing each of the five negative norms. Reduce a positive coordinate pair by the unit U=9+4√5 to the interval [√K,U√K), with reduced pair (x,y); equivalently x≥0 and 9x−20y<0. Then x<9√K. Enumerate all the seeds in that short interval. Every solution is X=(αU^k+βU^(−k))/2 with α=x+y√5, β=x−y√5<0 and k≥0. The listed seeds have x≥1, and successive X grow by at least 8, so for n≥72 we have k≤n and n>3k−6.

Apply [Matveev's multiplicative bound in Theorem 9.4 of Bugeaud–Mignotte–Siksek](https://arxiv.org/pdf/math/0403046#page=16) to (α/10),U,2 over the real degree-two field. The nonzero form satisfies

    0 < (α/10) U^k 2^(−n) − 1 = (144−βU^(−k))/(10·2^n) < 32·2^(−n).

Here α<1080, |β|<60; the polynomial 100T²−20xT−K bounds the modified height of α/10 by 12. The other two height bounds can be 3 and 2. The resulting real constant is less than 10^15. Thus (n−5)log 2 < 10^15(1+log n), which fails for n≥10^18 (use log 2>1/2, log 10<3, and compare derivatives beyond the endpoint).

Finally lift k at prime 2. Let A=[[9,20],[4,9]]. A^(2^t)≡I mod 2^(t+2) by repeated squaring. So to match X≡72 mod 2^72, test both lifts at each stage, rejecting a class only once its preserved low bits disagree. The smallest remaining k across all seeds exceeds 2.48·10^19. This contradicts n<10^18 and n>3k−6. The exponents n<72 are checked directly, completing the exclusion within the stated geometric regime.

```js
function smith(B){
 const A=B.map(r=>r.map(BigInt)),n=A.length,F=[];
 for(let t=0;t<n;t++){
  let i=t,j=t;while(i<n){j=t;while(j<n&&!A[i][j])j++;if(j<n)break;i++;}
  if(i===n)break;
  [A[i],A[t]]=[A[t],A[i]];for(let r=0;r<n;r++)[A[r][j],A[r][t]]=[A[r][t],A[r][j]];
  for(;;){
   let found=false;
   for(let r=t+1;r<n;r++)if(A[r][t]){
    let q=A[r][t]/A[t][t];for(let s=t;s<n;s++)A[r][s]-=q*A[t][s];
    if(A[r][t])[A[r],A[t]]=[A[t],A[r]];
    found=true;break;
   }
   if(found)continue;
   for(let s=t+1;s<n;s++)if(A[t][s]){
    let q=A[t][s]/A[t][t];for(let r=t;r<n;r++)A[r][s]-=q*A[r][t];
    if(A[t][s])for(let r=t;r<n;r++)[A[r][s],A[r][t]]=[A[r][t],A[r][s]];
    found=true;break;
   }
   if(found)continue;
   for(let r=t+1;r<n&&!found;r++)for(let s=t+1;s<n;s++)if(A[r][s]%A[t][t]){
    for(let l=t;l<n;l++)A[t][l]+=A[r][l];found=true;break;
   }
   if(!found)break;
  }
  F.push(Number(A[t][t]>0n?A[t][t]:-A[t][t]));
 }
 return F;
}

function trim(A){
 let n=A.length, rr=Array(n).fill(true), cc=rr.slice(), nr=Array(n).fill(0),nc=nr.slice(),one=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(A[i][j]){nr[i]++;nc[j]++;}
 for(;;){
 let i=nr.findIndex((x,i)=>rr[i]&&x<=1);
 if(i<0)break;
 if(nr[i]===0){rr[i]=false;continue;}
 const j=A[i].findIndex((v,j)=>v&&cc[j]);
 if(A[i][j]!==1){nr[i]=1000000;continue;}
 rr[i]=false;cc[j]=false;one++;
 for(let r=0;r<n;r++)if(rr[r]&&A[r][j]&&nr[r]<1000000)nr[r]--;
 }
 return {one,A:A.filter((_,i)=>rr[i]).map(r=>r.filter((_,j)=>cc[j]))};
}
function scan(L){
 const E=Array.from({length:L},()=>new Int16Array(L)),A=[];
 for(let j=0;j<L;j++)for(let k=0;k<L;k++)if(!(j&k)&&j+2*k<L)A.push([j+2*k,j*j+k*k,j,k]);
 A.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 let ct=0,odd=null,high={},maxtrim=0,old=false,eight=[];
 for(let i=0;i<A.length;){
  const [m,b]=A[i];do{const [,,j,k]=A[i++];E[j][k]++;E[k][j]++;}while(i<A.length&&A[i][0]===m&&A[i][1]===b);
  ct++;
  const B=E.slice(0,m+1).map(r=>Array.from(r.slice(0,m+1)));
  const a=trim(B);maxtrim=Math.max(maxtrim,...[a.A.length]);while(a.A.length<(a.A[0]?.length??0))a.A.push(Array(a.A[0].length).fill(0));for(const r of a.A)while(r.length<a.A.length)r.push(0);
  const s=smith(a.A),z=s.includes(8);if(z!==old){eight.push([m,b,z]);old=z;}
  for(const p of s)if(!high[p]){high[p]=[m,b];if(p>4)console.log({p,m,b});}
  if(s.some(x=>x&&x&(x-1))){odd={m,b,s};break;}
 }
 return {ct,maxtrim,odd,high,eight};
}
const check=scan(80); if(check.odd||JSON.stringify(check.eight)!=="[[72,1620,true],[72,1733,false]]")throw Error("Smith window");console.log(check);

// The wheel and Pell code have their own function names, and can run separately.
```

```js
function pr(P){return Array.from({length:P-1},(_,i)=>i+2).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;});}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ps=pr(10000).slice(1).map(p=>{
 let o=1,pow=2;while(pow!==1){pow=2*pow%p;o++;}
 const q=[];for(let j=0,a=1;j<o;j++,a=a*2%p)q.push((5*a*a+144*a)%p);
 const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
 return {p,o,q,S};});
const sq64=new Set(Array.from({length:64},(_,n)=>n*n%64)), survivors=[];
for(let c=1621;c<=1733;c++)if(sq64.has(c%64)&&c!==1681){
 let A=[0],L=1,used=[];
 for(const {p,o,q,S} of ps){
  const rep=o/gcd(o,L),N=L*rep;
  if(N>1e7||A.length*rep>1e7)continue;
  const B=[];for(const x of A)for(let x1=x;x1<N;x1+=L)if(S[(q[x1%o]+c)%p])B.push(x1);
  if(B.length===A.length&&N===L)continue;
  A=B;L=N;used.push(p);
  if(A.length===0)break;
 }
 if(A.length)survivors.push({c,L,count:A.length,A:A.slice(0,10).sort((a,b)=>a-b),least:A.reduce((m,x)=>Math.min(m,x<18?x+L:x),Infinity),used});
}
if(survivors.map(s=>s.c).join()!=="1633,1649,1664,1700,1721")throw Error("wheel");console.log(survivors);

```

```js
function isqrt(v){if(!v)return 0n;let x=1n<<BigInt((v.toString(2).length+1)>>1);for(;;){const y=(x+v/x)>>1n;if(y>=x)return x;x=y;}}
const CS=[1633,1649,1664,1700,1721];
const M=1n<<72n;
function mul(A,B){return [(A[0]*B[0]+A[1]*B[2])%M,(A[0]*B[1]+A[1]*B[3])%M,(A[2]*B[0]+A[3]*B[2])%M,(A[2]*B[1]+A[3]*B[3])%M];}
function lift(X,Y){
 let vals=[[X,Y,0n]],A=[9n,20n,4n,9n];
 for(let t=0;t<70;t++){
  const T=1n<<BigInt(t),m=8n*T-1n,w=[];
  for(const [x,y,k] of vals){
   if(!((x-72n)&m))w.push([x,y,k]);
   const X=(A[0]*x+A[1]*y)%M,Y=(A[2]*x+A[3]*y)%M;
   if(!((X-72n)&m))w.push([X,Y,k+T]);
  }
  vals=w;A=mul(A,A);if(!vals.length)break;
 }
 return vals.map(([x,y,k])=>k);
}
for(const c of CS){
 const K=5n*BigInt(c)-5184n,seeds=[];
 for(let x=0n;x<=9n*(isqrt(K)+1n);x++){
  const v=x*x+K,y=isqrt(v/5n);
  if(5n*y*y!==v)continue;
  // y>0 and reduced seed is equivalent to previous X<0;
  // use 9*x-20*y for the previous X under unit inverse.
  if(9n*x-20n*y>=0n)continue;
  const ks=lift(x,y);
  if(ks.some(k=>3n*k-6n<=10n**18n))throw Error("live small k "+[c,x,y,ks]);
  seeds.push([String(x),String(y),ks.length,ks.length?String(ks.reduce((a,b)=>a<b?a:b)):null]);
 }
 const small=[];for(let n=0;n<72;n++){
  const q=1n<<BigInt(n),v=5n*q*q+144n*q+BigInt(c),r=isqrt(v);
  if(r*r===v)small.push([n,String(r)]);
 }
 console.log({c,K:String(K),seeds,small});
}
```
