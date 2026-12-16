# Exact first moment and joint modulus 2,191,189 at the octic frontier

For both remaining million-width shapes \((16,320)\) and \((32,192)\), one distinct flip subset per shape has all eight rounded slab counts **and the first moment exact**, and degrees two through four simultaneously correct modulo **\(2,191,189=7\cdot11^2\cdot13\cdot199\)**. This combines the [previous exact-first-moment switch](https://github.com/eliottcassidy2000/math/blob/c9aae4a21587b106f7cbabd01caa69bbf462d3d6/research/gilbreath-octic-million-width-exact-first-moment-joint-modular-repair.md) with the [large composite digit lift](https://github.com/eliottcassidy2000/math/blob/d557039631b614fa20d6d44fc696ca3548adb6ad/research/gilbreath-octic-million-width-simultaneous-modulus-2268455.md). The earlier large modulus did not preserve the first moment.

At current modulus Q, switch the selected outer pair \(\{j,j+g+1\}\) to the inner pair \(\{j+1,j+g\}\) in a single slab, with \(g=Q\) except \(g=2\) at \(Q=1\). Its count and index sum are unchanged. In grade k its binomial contribution is
\[
-\left(\binom{j+g}{k-1}-\binom j{k-1}\right).
\]
For \(2\le k\le4\) the contribution is divisible by Q and the quotient as a polynomial in j has degree \(k-2\), with leading coefficient \(-(g/Q)/(k-2)!\) over the next prime \(p\). Since \(p\ge7\), three distinct starts \(j\equiv0,2,4\bmod p\) give an invertible system. The proof does not require \(p\nmid Q\), so the second factor at 11 is a genuine lift. For \(p-1\) disjoint switches of each type, solve the three next-digit residuals by choosing actual switch counts.

Process primes \(7,11,11,13,199\), allocating reserve endpoints in reverse stage order, to place the largest gap 11,011 before filling the remaining slots. Mark the outer pairs selected and set aside slots 0–31 for one flexible flip. Fill remaining quotas initially using the smallest available slots in each slab. Increase the total sum by taking each selected index as far right as possible, processing rightmost first and stopping before exceeding the target; the reserved flexible flip absorbs a shortfall below 32. The replay actually leaves shortfall zero on both shapes, so it uses slot zero. As every subsequent digit switch preserves that sum—and every reserve is physically disjoint—no moment or slab count is being assumed from a fractional bank.

The five final binomial sums are:
\[
\begin{array}{c|rrrrr}
(16,320)&45070&3302993564&157919601295775&5375302772790996082&141095774602686392416390\\
(32,192)&40926&3102832264&154730006365253&5411833611075806251&144495237022222611953549.
\end{array}
\]
The digit switch counts for the first shape are \((4,1,6),(4,4,6),(1,9,1),(8,6,6),(25,59,5)\); for the second they are \((3,5,2),(10,0,4),(6,6,9),(9,10,11),(64,41,47)\). The replay recomputes every sum from the final distinct subset. The differences at grades 2–4 are nonzero multiples of the stated modulus, so this does not settle exact integer octic cancellation or any prime-wall claim.

```js
function solve(data, ps) {
 const [x,z,c,d]=data,N=131072,S=16384,h=48384,slab=j=>j>>14;
 const C=(j,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(j-i+1)/BigInt(i);return v};
 const target=c.map((_,k)=>C(N,k+1)/2n+c.slice(0,k+1).reduce((s,v,i)=>s+BigInt(v)*C(h,k-i),0n));
 const U=new Uint8Array(N), quota=d.slice();
 for(let i=0,k=Number(target[0])-d.reduce((a,b)=>a+b,0);i<k;i++)quota[i]++;
 const original=quota.slice(); for(let j=0;j<32;j++)U[j]=3; quota[0]--;
 for(let j of [h,h+x/2,h+z/2,h+(x+z)/2])U[j]=3;
 let Q=1,stages=[];for(let p of ps){stages.push({p,Q,g:Q===1?2:Q,R:[[],[],[]]});Q*=p}
 for(let {p,g,R} of stages.slice().reverse()){
 for(let r=0;r<3;r++)for(let j=2*r;j+g+1<N&&R[r].length<p-1;j+=p){
  const k=j+g+1,s=slab(j);if(s!==slab(k)||U[j]||U[j+1]||U[k-1]||U[k]||quota[s]<2)continue;
  U[j]=U[k]=1;U[j+1]=U[k-1]=2;quota[s]-=2;R[r].push(j);
 }}
 if(stages.some(({p,R})=>R.some(r=>r.length!==p-1))) return {bad:"reserves",stages:stages.map(({p,R})=>[p,R.map(r=>r.length)])};
 let sum=0;const lines=Array.from({length:8},()=>[]);
 for(let j=0;j<N;j++)if(U[j]===1)sum+=j;else if(U[j]===0)lines[slab(j)].push(j);
 const choice=quota.map((k,t)=>{if(k>lines[t].length||k<0)throw "quota";return Array.from({length:k},(_,i)=>{sum+=lines[t][i];return i});});
 const req=Number(target[1]);if(sum>req)return{bad:"first low",sum,req};
 outer: for(let j=0;j<8;j++){
  const a=lines[j],v=choice[j],k=v.length;
  for(let i=k-1;i>=0;i--){const t=req-sum+a[i],r=a.length-k+i;
   if(a[r]<=t){v[i]=r;sum+=a[r]-a[i];continue}
   let lo=i,hi=r;while(lo+1<hi){let m=(lo+hi)>>1;if(a[m]<=t)lo=m;else hi=m}v[i]=lo;sum+=a[lo]-a[i];break outer;
  }
 }
 const short=req-sum;if(short<0||short>=32)return{bad:"first gap",short};
 U[short]=1;for(let j=0;j<8;j++)for(let i of choice[j])U[lines[j][i]]=1;
 let M0=Array(5).fill(0n);for(let j=0;j<N;j++)if(U[j]===1)for(let k=0;k<=4;k++)M0[k]+=C(j,k);
 const delta=(j,g,k)=>C(j+1,k)+C(j+g,k)-C(j,k)-C(j+g+1,k);
 let counts=[];
 for(let {p,Q:q,g,R} of stages){let P=BigInt(p),L=BigInt(q),mod=x=>Number((x%P+P)%P),wrap=x=>(x%p+p)%p, div=x=>{if(x%L)throw "division";return x/L};
 let M=Array.from({length:3},(_,k)=>[...R.map(r=>mod(div(delta(r[0],g,k+2)))),mod(div(target[k+2]-M0[k+2]))]);
 for(let i=0;i<3;i++){let a=M.findIndex((r,j)=>j>=i&&r[i]);if(a<0)throw "pivot";[M[i],M[a]]=[M[a],M[i]];let u=1;while(wrap(u*M[i][i])!==1)u++;M[i]=M[i].map(v=>wrap(v*u));for(let j=0;j<3;j++)if(j!==i){let b=M[j][i];M[j]=M[j].map((x,k)=>wrap(x-b*M[i][k]));}}
 const v=M.map(r=>r[3]);counts.push(v);for(let i=0;i<3;i++)for(let j of R[i].slice(0,v[i])){U[j]=U[j+g+1]=2;U[j+1]=U[j+g]=1;for(let k=2;k<=4;k++)M0[k]+=delta(j,g,k);}
 }
 let F=Array(5).fill(0n),sums=Array(8).fill(0);for(let j=0;j<N;j++)if(U[j]===1){sums[slab(j)]++;for(let k=0;k<=4;k++)F[k]+=C(j,k);}
 if(sums.some((x,i)=>x!==original[i])||F.some((x,i)=>x!==M0[i])||F[0]!==target[0]||F[1]!==target[1]||F.some((x,i)=>(x-target[i])%BigInt(Q)))throw "verify";
 return {Q,short,counts,F:F.map(String),difs:F.map((x,i)=>String(x-target[i]))};
}
const data=[[16,320,["-20466","-1714020","-92772195","-3740958335","-119954980578"],[10484,1965,2047,2048,2048,6425,13812,6238]],[32,192,["-24610","-1372024","-47298298","-1206163514","-24401017387"],[10970,688,625,1024,1024,5489,15360,5743]]];
for(const row of data) console.log(solve(row,[7,11,11,13,199]));
```
