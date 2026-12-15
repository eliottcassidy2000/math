# Localize the mod-five wheel in the 248-gap chart, or localize all three wheels

Use the five exact anchors at (−235,−182,−1,0,+120) and the ordered mod-48 chart in the [two-row guard certificate](https://github.com/eliottcassidy2000/math/blob/3187c8a978eb2b05adcb6f0723653d043880fe4a/research/gilbreath-248-mod48-three-wheel-primes-moving-support.md). Because mod 48 already fixes every residue mod 3, this note only counts the additional wheel tests at 5,7,13.

## The folded guard needs no mod-five checks in either outer sector

Keep 7 and 13 throughout but apply 5 only in the middle sector from −182 to −1. The three nontrivial sector counts are **4,638 × 14,364 × 72 = 4,796,656,704** increasing lifts, versus 7,239,456 with the same uniform wheel everywhere. There are still exactly the same two depth-172 rows, and hence the same guard and seven exact upper bounds. The head can take 105 folds to reset and the right sector can take 63. The original supports' separation is not enough by itself to conclude gluing; instead the replay forms their moving difference supports, at every depth, by comparing each sector lift on the common reference context. No binary difference gate reads parents affected by two different sectors. Induction therefore identifies every joint fold with the corresponding one-sector deviation from the reference. The two outer deviations are gone by depth 172; only the old middle-sector class remains. This is not a claim that 5 can be omitted inside the middle sector.

## The old *exact input fiber* needs only 38 named divisibility checks

For a different target, preserve **all and only** the 7,239,456 input lifts of the uniform {5,7,13} wheel. The minimum numbers of named (slot, prime) checks are respectively **8,20,10** on the three sectors. There are exactly **3×8×8=192** minimum banks. One explicit bank is returned by the replay. Within these counts, the slots at which a mod-five check is forced number 5,11,3; if 7 and 13 remain uniform, these same 19 mod-five checks suffice for the old input fiber.

The count and lower bound use the raw monotone-register paths, not a height test. Removing a check from the full observation set detects checks present in every equivalent bank. Given a tentative bank, a two-state dynamic program on the register finds an increasing lift that passes the bank but violates some omitted check. Any successful extension must include one of the queries violated by that particular lift, so branching over those queries is exhaustive. The flag records whether a violation has already occurred. Count with arbitrary-precision integers and deduplicate candidate query sets. Anchors separate the sectors, so the local optima add and the numbers of choices multiply.

Preserving the input family and preserving a guard verdict are different targets. The 38-check lower bound is only for the former, and none of these finite checks proves a uniform envelope for primes.

## Replays

```js
function moving() {
const z=(()=>{const assert=b=>{if(!b)throw Error("fixture")};const P0 = 191913031;
function isPrime(x) {
  if (x % 2 === 0) return x === 2;
  for (let q=3;q*q<=x;q+=2) if (x%q === 0) return false;
  return true;
}
const p=[];
for (let x=P0-10000;x<=P0+5000;x+=2) if(isPrime(x)) p.push(x);
const j=p.indexOf(P0);
assert(p[j-1]===191912783);
function lift(T, M, wheel) {
  const N=T.length-1, r=[T[0]];
  for(let i=1;i<=N;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
  const K=(T[N]-r[N])/M;
  assert(Number.isInteger(K) && K>=0);
  const can=Array.from({length:N+1},()=>Array(K+1).fill(false));
  can[N][K]=true;
  for(let i=N-1;i>=0;i--) {
    let any=false;
    for(let k=K;k>=0;k--) {
      any=any || can[i+1][k];
      can[i][k]=any && wheel.every(q=>(r[i]+M*k)%q!==0);
    }
  }
  function* go(i,k,A) {
    if(i>N){yield A.slice();return;}
    for(let l=k;l<=K;l++) if(can[i][l]){
      A.push(r[i]+M*l);
      yield* go(i+1,l,A);
      A.pop();
    }
  }
  return [...go(1,0,[T[0]])];
}


const full=p.slice(j-235,j+121),A=Int16Array.from(full.map(v=>v-full[0]));
const ref=[A];for(let t=1;t<=172;t++){const b=ref.at(-1);ref.push(Int16Array.from(b.slice(1).map((v,i)=>Math.abs(v-b[i]))));}
const Ls=[0,53,235],Rs=[53,234,355],cache=new Map;
function sector(i,W){
 const key=[i,W.join(',')].join('/');if(cache.has(key))return cache.get(key);
 const [l,h]=[Ls[i],Rs[i]], rows=lift(full.slice(l,h+1),48,W);
 const S=ref.map(a=>new Uint8Array(a.length)), V=new Set();let reset=0;
 let X=new Int16Array(A.length),Y=new Int16Array(A.length);
 for(const r of rows){X.set(A);for(let k=0;k<r.length;k++)X[l+k]=r[k]-full[0];
  let n=A.length;
  for(let t=0;t<=172;t++,n--){const v=ref[t],S0=S[t];let neq=false;for(let k=0;k<n;k++)if(X[k]!==v[k]){S0[k]=1;neq=true;}
   if(!neq){reset=Math.max(reset,t);break;}
   if(t===172){V.add(Array.from(X.slice(0,n)).join());reset=173;break;}
   for(let j=0;j<n-1;j++)Y[j]=Math.abs(X[j+1]-X[j]);[X,Y]=[Y,X];
  }
 }
 const ans={S,reset,V,count:rows.length,W};cache.set(key,ans);return ans;
}
function mix(w){const Z=w.map((q,i)=>sector(i,q));let touch=null;
 outer:for(let t=0;t<172;t++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
  const X=Z[i].S[t],Y=Z[j].S[t];for(let a=0;a<X.length;a++)if(X[a]&&(Y[a]||Y[a+1]||Y[a-1])){touch=[t,a-t-235,i,j];break outer;}
 }
 return {w,touch,counts:Z.map(k=>k.count),resets:Z.map(k=>k.reset),rowClasses:Z.map(k=>1+k.V.size)};
}
return mix([[7,13],[5,7,13],[7,13]]);})();return z;
}
const w=moving();
if(w.touch!==null||w.counts.join()!=="4638,14364,72"||w.resets.join()!=="105,173,63"||w.rowClasses.join()!=="1,2,1")throw Error(JSON.stringify(w));
console.log(w);
```

```js
function sparse() {
const z=(()=>{const assert=b=>{if(!b)throw Error("fixture")};const P0 = 191913031;
function isPrime(x) {
  if (x % 2 === 0) return x === 2;
  for (let q=3;q*q<=x;q+=2) if (x%q === 0) return false;
  return true;
}
const p=[];
for (let x=P0-10000;x<=P0+5000;x+=2) if(isPrime(x)) p.push(x);
const j=p.indexOf(P0);
assert(p[j-1]===191912783);
function lift(T, M, wheel) {
  const N=T.length-1, r=[T[0]];
  for(let i=1;i<=N;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
  const K=(T[N]-r[N])/M;
  assert(Number.isInteger(K) && K>=0);
  const can=Array.from({length:N+1},()=>Array(K+1).fill(false));
  can[N][K]=true;
  for(let i=N-1;i>=0;i--) {
    let any=false;
    for(let k=K;k>=0;k--) {
      any=any || can[i+1][k];
      can[i][k]=any && wheel.every(q=>(r[i]+M*k)%q!==0);
    }
  }
  function* go(i,k,A) {
    if(i>N){yield A.slice();return;}
    for(let l=k;l<=K;l++) if(can[i][l]){
      A.push(r[i]+M*l);
      yield* go(i+1,l,A);
      A.pop();
    }
  }
  return [...go(1,0,[T[0]])];
}


const A=p.slice(j-235,j+121), W=[5,7,13], out=[];
function solve(l,r){
 const a=A.slice(l,r+1),N=r-l,R=[a[0]];for(let i=1;i<=N;i++)R.push(R[i-1]+1+(a[i]-a[i-1]-1)%48);
 const K=(a[N]-R[N])/48, inc=Array.from({length:N},(_,i)=>Array.from({length:K+1},(_,j)=>W.flatMap((p,z)=>(R[i]+48*j)%p?[]:[3*i+z])));
 const tests=Array.from({length:3*N-3},(_,j)=>j+3), all=new Set(tests);
 function ct(mask){let D=Array(K+1).fill(0n);D[K]=1n;
  for(let i=N-1;i>=1;i--)for(let k=K,s=0n;k>=0;k--){s+=D[k];D[k]=inc[i][k].some(z=>mask.has(z))?0n:s;}
  return D.reduce((a,b)=>a+b,0n);}
 const target=ct(all),ess=[];for(let i of tests){all.delete(i);if(ct(all)!==target)ess.push(i);all.add(i);}
 function witness(S){
 const D=Array.from({length:N+1},()=>Array.from({length:K+1},()=>[1e6,1e6])), J=Array.from({length:N+1},()=>Array.from({length:K+1},()=>[-1,-1]));D[N][K]=[1e6,0];
 for(let i=N-1;i>=1;i--)for(let prev=K;prev>=0;prev--)for(let seen=0;seen<2;seen++){
  let best=1e6,jbest=-1;
  for(let j=prev;j<=K;j++){const V=inc[i][j];if(V.some(v=>S.has(v)))continue;
   const score=V.length+D[i+1][j][seen||+!!V.length];
   if(score<best){best=score;jbest=j;}}
  D[i][prev][seen]=best;J[i][prev][seen]=jbest;
 }
 if(D[1][0][0]>=1e6)return null;
 let j=0,seen=0,V=[];for(let i=1;i<N;i++){j=J[i][j][seen];const vv=inc[i][j];V.push(...vv);seen=seen||+!!vv.length;}
 return V;
 }
 const memo=new Set;let visits=0;const solutions=new Map();
 function dfs(S,k){let z=[...S].sort((a,b)=>a-b).join();if(memo.has(z))return null;memo.add(z);visits++;let v=witness(S);if(v===null){solutions.set(z,S);return S;}if(k===0)return null;
 let sol=null;for(const y of v){const T=new Set(S);T.add(y);const u=dfs(T,k-1);if(u)sol=u;}return sol;
 }
 const pretty=S=>[...S].map(v=>[l-235+Math.floor(v/3),W[v%3]]);
 for(let k=0;k<8;k++){memo.clear();solutions.clear();let S=dfs(new Set(ess),k);if(S){if(ct(S)!==target)throw Error('bad');return {span:[l-235,r-235],target:String(target),ess:pretty(ess),one:pretty(S),extra:k,visits,solutions:solutions.size};}}
 throw Error('no result');
}
return [[0,53],[53,234],[235,355]].map(([l,r])=>solve(l,r));})();return z;
}
const v=sparse();
if(v.map(x=>x.one.length).join()!=="8,20,10"||v.map(x=>x.solutions).join()!=="3,8,8")throw Error(JSON.stringify(v));
console.log(v);
```
