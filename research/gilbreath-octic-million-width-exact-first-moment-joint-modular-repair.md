# Distinct flips with exact slab counts and first moment, plus joint modulus 210

The [adjacent-exchange construction](https://github.com/eliottcassidy2000/math/blob/107f2804a071acc98c1993e74d8dd86ea58f2876/research/gilbreath-octic-million-width-modular-swaps-preserve-slab-counts.md) imposed the eight integer slab counts and repaired all higher moments modulo one prime. For both remaining million-width fractional charts, one can impose **the exact first moment too**, and the remaining degrees two through four **simultaneously modulo 210=2·3·5·7** in one distinct flip subset. Additional joint moduli verified separately are 240, 252, 315, 357 and 359. This does not make all higher moments exact and does not combine the listed moduli into one subset.

## Four-slot switches preserve the first moment

At slot j use the switch {j,j+h+1} to {j+1,j+h}. It preserves cardinality and index sum within the same slab. In degrees two through four of the binomial basis its differences are −Δ₁Δ_h binom(j,k). These are integer-valued polynomials of degrees 0,1,2 with respective leading coefficients −h,−h,−h/2. At starts 0,A,2A the resulting determinant has magnitude h³A³ (the Vandermonde factor supplies the two). For odd modulus q use h=2,A=4 and repeat blocks spaced q. For the tested even moduli use h=17,A=19 and spacing 2q. Integer-valued quadratic binomial moments are periodic mod an odd q after q slots and mod an even q after 2q slots. The determinant is a unit for these choices. Reserve q−1 disjoint copies of every type; each modular coefficient is then an actual number of switches. The replay verifies that no block crosses a slab endpoint or a removed hole slot.

## Fill the low moments before switching

Install all reserve switches in their initial outer-pair configuration. Leave the first 32 positions for exactly one flexible flip. In each slab, among remaining uncommitted slots start at the smallest possible sum for its remaining quota. Move selected slots toward the right one at a time, rightmost first. Entire moves that stay below the target can be taken in one step. At the first move crossing the target, back off to the last available position below it. The replay verifies that the total target was bracketed and the remaining integer shortfall is in 0,…,31; choose that index from the flexible first block. This constructs the exact first binomial moments 3,302,993,564 and 3,102,832,264, respectively, on the two charts. Apply the three modular switch counts afterward. The five sums and all eight slab counts are recomputed from physical positions.

## Exact replay

```js
const build = (kind,q)=>{
 const data=[[16,320,[-20466n,-1714020n,-92772195n,-3740958335n,-119954980578n],[10484,1965,2047,2048,2048,6425,13812,6238]],[32,192,[-24610n,-1372024n,-47298298n,-1206163514n,-24401017387n],[10970,688,625,1024,1024,5489,15360,5743]]];
 const [x,z,c,d]=data[kind], N=131072,S=N/8,h=48384, slab=j=>Math.floor(j/S);
 const C=(j,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(j-i+1)/BigInt(i);return v};
 const y=c.map((_,k)=>C(N,k+1)/2n+c.slice(0,k+1).reduce((s,v,i)=>s+v*C(h,k-i),0n));
 const B=new Uint8Array(N), quota=d.slice(), rem=Number(y[0])-d.reduce((s,x)=>s+x,0);
 for(let i=0;i<rem;i++)quota[i]++;
 const holes=[h,h+x/2,h+z/2,h+(x+z)/2];for(const i of holes)B[i]=3;
 for(let j=0;j<32;j++)B[j]=3;quota[0]--;
 const bank=[[],[],[]];let blocks=0;const step=q%2?4:19, reach=q%2?3:18, stride=q%2?q:2*q;
 for(let j=stride; j+2*step+reach<N && blocks<q-1;j+=stride){
 if(slab(j)!==slab(j+2*step+reach)||holes.some(k=>j<=k&&k<=j+2*step+reach))continue;
 for(let i=0;i<3;i++){
  const k=j+step*i;bank[i].push(k);B[k]=B[k+reach]=1;B[k+1]=B[k+reach-1]=2;quota[slab(k)]-=2;
 }
 blocks++;
 }
 if(blocks<q-1||quota.some(x=>x<0))throw ["bank",q,blocks];
 let sum=0;for(let i=0;i<N;i++)if(B[i]===1)sum+=i;
 const lines=Array.from({length:8},()=>[]);for(let i=0;i<N;i++)if(B[i]===0)lines[slab(i)].push(i);
 const choice=quota.map((k,t)=>{if(k>lines[t].length)throw "quota";const a=[];for(let j=0;j<k;j++){sum+=lines[t][j];a.push(j);}return a});
 const target=Number(y[1]);if(sum>target)throw ["low",sum,target];
 outer:for(let j=0;j<8;j++){
  const a=lines[j], vs=choice[j], k=vs.length;
  for(let i=k-1;i>=0;i--){
   const arg=target-sum+a[i],max=a.length-k+i;
   if(a[max]<=arg){vs[i]=max;sum+=a[max]-a[i];continue;}
   let lo=i,hi=max;while(lo+1<hi){let m=(lo+hi)>>1;if(a[m]<=arg)lo=m;else hi=m;}
   vs[i]=lo;sum+=a[lo]-a[i];break outer;
  }
 }
 if(target-sum<0||target-sum>=32)throw ["gap",target,sum];
 B[target-sum]=1;
 for(let j=0;j<8;j++)for(let i of choice[j])B[lines[j][i]]=1;
 const bq=BigInt(q),mod=x=>Number((x%bq+bq)%bq), wrap=x=>(x%q+q)%q;
 const vec=(j,k)=> (C(j+1,k)+C(j+reach-1,k)-C(j,k)-C(j+reach,k));
 const M=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>mod(vec(step*j,i+2))));
 const raw=Array(5).fill(0n);for(let j=0;j<N;j++)if(B[j]===1)for(let k=0;k<=4;k++)raw[k]+=C(j,k);
 if(raw[0]!==y[0]||raw[1]!==y[1])throw "targets";
 // The binomial evaluation basis has determinant a power of two, hence invertible for odd q.
 const a=[...M.map((R,i)=>[...R,mod(y[i+2]-raw[i+2])])];
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let i=0;i<3;i++){
  const j=a.findIndex((R,j)=>j>=i&&gcd(R[i],q)===1);if(j<0)throw ["pivot",a,q];
  [a[i],a[j]]=[a[j],a[i]];let t=1;while(wrap(t*a[i][i])!==1)t++;a[i]=a[i].map(v=>wrap(v*t));
  for(let j=0;j<3;j++)if(j!==i){let t=a[j][i];a[j]=a[j].map((v,k)=>wrap(v-t*a[i][k]));}
 }
 for(let i=0;i<3;i++)for(const j of bank[i].slice(0,a[i][3])){B[j]=B[j+reach]=2;B[j+1]=B[j+reach-1]=1;}
 const v=Array(5).fill(0n);const counts=Array(8).fill(0);for(let j=0;j<N;j++)if(B[j]===1){counts[slab(j)]++;for(let k=0;k<=4;k++)v[k]+=C(j,k);}
 if(v[0]!==y[0]||v[1]!==y[1]||v.some((x,k)=>mod(x-y[k]))||counts.some((k,i)=>k!==d[i]+Number(i<rem)))throw "wrong";
 return {kind,q,blocks,first:String(v[1]),r:target-sum,flips:a.map(r=>r[3]),dif:v.map((x,k)=>String(x-y[k]))};
};
for(const q of [210,240,252,315,357,359]) for(let k=0;k<2;k++)console.log(build(k,q));
```

At q=210 the switch counts are respectively (72,24,203) and (79,91,209) for the three types. These are common solutions to all four prime tests at once, not independent prime-by-prime subsets. The unresolved step is obtaining the full integer values in degrees two through four at this width.
