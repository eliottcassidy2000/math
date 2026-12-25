# All-height degree-nine moment certificates for one replacement of either 13-runner founder (2026-12-25)

**Theorem.** Let (B) be obtained by deleting one speed from either `{1,...,13}` or `{1,...,11,13,24}`. For every positive integer (v\notin B), the 13-speed set (B\cup\{v\}) has a positive danger-count certificate of degree at most nine at `lambda=1/14`, unless it is one of those two founders. The founders have zero strict good mass (but do have boundary lonely times, as in the earlier census). This is an all-height one-replacement theorem, not the full LRC or a universal degree-nine ceiling.

The degree nine is sharp within the one-replacement family: besides the two examples through speed 24, the card `{1,...,11,13,36}` needs degree nine. Its degree-nine root set is `{1,2,3,5,6,8,9,12,13}`.

## Uniform fast-speed gate

Write (D_B(t)=\sum_{b\in B}1_{\|bt\|<1/14}), ignoring endpoints for measure; (D=D_B+I_v). Normalize the candidate polynomial by positive constant, so use (P(x)=\prod_{r\in R}(r-x)) with (P(i)\le0) at every (i=1,...,13). If its integrated expectation is positive, strict good mass is positive. Let (g(t)=P(D_B(t)+1)-P(D_B(t))). Then
```
E P(D) = L + integral g(t)(I_v(t)-1/7) dt,
L = integral [6P(D_B)+P(D_B+1)]/7 dt.
```
The primitive of (I_v-1/7), zero at both endpoints, lies in ([-3/(49v),3/(49v)]): it rises with slope 6/7 to the first 1/(14v), falls with slope -1/7 for the next 12/(14v), then rises again. Integration by parts across the exact base partition yields
```
E P(D) >= L - 3 TV(g)/(49v).
```
This is a conditional-moment transfer, and uses the *actual* discontinuities of the twelve retained runners, not the variance of an unconditional marginal. For each of the 25 distinct deletions, choose one of the 70 degree-nine root polynomials minimizing floor(3 TV/(49 L)) among L>0. (Every odd degree-nine admissible root pattern consists of root 1 and four consecutive pairs.) All cutoffs are at most 78; the lists in deletion order of the two founders are
```
4,11,15,25,33,78,10,13,15,26,24,51,52
10,11,15,26,36,31,11,57,15,26,22,45,[shared 51]
```
The common deletion is A without 12 = B without 24. Above these cutoffs the same polynomial works at every height.

## Exact finite tail

For a base with Q=lcm(14b), let its intervals have endpoints a/Q,b/Q and constant danger d. Put h=va, q=Q, r=h mod q. The cumulative additional danger measure, with denominator (14vQ), is precisely
```
G(a)=2q floor(h/q)+min(14r,q)+max(14r-13q,0).
```
On each interval add (G(b)-G(a)) to bin d+1 and the remaining (14v(b-a)-[G(b)-G(a)]) to bin d. This evaluates even extremely large v without enumerating its v individual teeth. Sweep the finite tail for each cutoff; there are 386 (base, replacement) tests, including 26 founder occurrences, and 360 positive cases. Minimum certificate degrees are 6:129, 7:216, 8:12, 9:3 (per marked base, not deduplicated sets). The three degree-nine cards are `{1,2,3,4,5,6,7,8,9,11,12,13,20}`, `{1,...,11,13,36}`, and `{1,2,3,4,5,6,7,8,9,11,13,20,24}`.

For minimality use the polyhedron of degree <=d polynomials with P(0)=1 and P(i)<=0 (i=1..13). It contains no lines since evaluation at 13 distinct points is injective on the d free coefficients; the objective is bounded by mass at zero and attains a maximum at a vertex. A vertex has d independent active constraints, hence exactly d distinct positive integer roots. Enumerate all admissible root patterns for d<=9 (314 total). Thus the finite minimum degrees really are minima, not merely first discoveries.

For v=36 the exact bin numerators, denominator 2542700160, are
```
2018016,1312996608,854931168,216358128,47423376,38342304,18738720,
6486480,5045040,4036032,3302208,5080320,17851680,10090080
```
In particular p0=1/1260.

## Connections
- [HYP-2973, danger-count moment dual gate](https://github.com/eliottcassidy2000/math/blob/8abe0b9bffefcb879865fd10f9788391c922e680/05-knowledge/hypotheses/HYP-2973-lrc14-danger-count-moment-dual-gate.md): keep the full marked D distribution before polynomial optimization.
- [Farey-cell void](https://github.com/eliottcassidy2000/math/blob/8abe0b9bffefcb879865fd10f9788391c922e680/01-canon/theorems/THM-622-farey-cell-void-reduction.md): the exact base endpoint sweep retains all intervals and isolated hits separately.
- [conditional suffix-gcd branch law](https://github.com/eliottcassidy2000/each-problem/commit/e1f8e789126974df348ec8e0e89c51da81538d2d): fast frequency transfer should be conditioned on the shared underlying cell. The next obstacle for two replacements is two fast teeth with small relative difference: their joint conditional law need not factor as independent Bernoulli variables.
- [degree-nine finite bank](https://github.com/eliottcassidy2000/each-problem/commit/fc6ec55382a7e9987cff87b296d8fdadae175353): this supplies the unbounded-height extension for one deletion only.

## Independent exact replay (Node/JS)
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const P=[];
for(let mask=1;mask<8192;mask++){
 let R=[]; for(let i=0;i<13;i++)if(mask>>i&1)R.push(i+1);
 if(R.length>9)continue;
 let Z=Array.from({length:14},(_,i)=>R.reduce((t,r)=>t*BigInt(r-i),1n));
 if(Z.slice(1).every(x=>x<=0n))P.push({R,Z});
}
P.sort((a,b)=>a.R.length-b.R.length);
const seeds=[Array.from({length:13},(_,i)=>i+1),[1,2,3,4,5,6,7,8,9,10,11,13,24]];
let seen=new Set(),hist={},zeros=0,count=0,cutoffs=[];
for(let seed of seeds)for(let del of seed){
 let B=seed.filter(x=>x!==del),key=B.join();
 if(seen.has(key))continue;seen.add(key);
 let Q=B.reduce((p,x)=>p*(14*x)/gcd(p,14*x),1),q=BigInt(Q);
 let ev=new Map([[0,0],[Q,0]]);
 for(let v of B)for(let k=0;k<v;k++)for(let [r,delta] of [[1,-1],[13,1]]){
  let t=(14*k+r)*(Q/(14*v));ev.set(t,(ev.get(t)||0)+delta);
 }
 let x=0,D=12,I=[],p=Array(13).fill(0n);
 for(let [t,delta] of [...ev].sort((a,b)=>a[0]-b[0])){
  if(t>x){I.push([BigInt(x),BigInt(t),D]);p[D]+=BigInt(t-x);}
  x=t;D+=delta;
 }
 let Lcut=null;
 for(let {R,Z:z} of P.filter(r=>r.R.length===9)){
  let num=p.reduce((s,zp,i)=>s+zp*(6n*z[i]+z[i+1]),0n);
  if(num<=0n)continue;
  let tv=0n;
  for(let j=1;j<I.length;j++){
   let i=I[j][2],k=I[j-1][2],v=z[i+1]-z[i]-z[k+1]+z[k];
   tv+=v<0n?-v:v;
  }
  let c=3n*q*tv/(7n*num);if(Lcut===null||c<Lcut)Lcut=c;
 }
 if(Lcut===null)throw Error('no fast certificate');
 cutoffs.push(Number(Lcut));
 for(let v=1;v<=Number(Lcut);v++){
  if(B.includes(v))continue;count++;
  let p=Array(14).fill(0n),V=BigInt(v);
  function G(t){let h=V*t,r=h%q;return 2n*q*(h/q)+(14n*r<q?14n*r:q)+(14n*r>13n*q?14n*r-13n*q:0n);}
  for(let [a,b,d] of I){let m=G(b)-G(a);p[d]+=14n*V*(b-a)-m;p[d+1]+=m;}
  let opt=P.find(({Z})=>Z.reduce((s,z,i)=>s+z*p[i],0n)>0n);
  if(!opt){
   if(p[0]!==0n||!seeds.some(s=>s.join()===B.concat(v).sort((a,b)=>a-b).join()))throw Error('unexpected failure');
   zeros++;
  }else hist[opt.R.length]=(hist[opt.R.length]||0)+1;
 }
}
console.log({cutoffs,count,zeros,hist});
```
