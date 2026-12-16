# Assigning unequal jet caps with an erased report: exact matching algorithms

**Local model only.** This extends [Hardy's free cap assignment without whole-report losses](https://github.com/eliottcassidy2000/absolute-shtuka/blob/acfa26e2aa88dc5d04a06f85b5f357737d970d32/sources/project04-heterogeneous-jet-caps-sorting-and-dominance-width.md#tame-assignment-the-residue-sensitive-sorting-rule) and uses the [exact named-cap subset criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff0e61e706ceac121ff1e1c89ec29972b537d172/sources/project04-heterogeneous-truncation-caps-np-complete-verification.md). The inputs are a fixed multiset of purchased positive lengths h_i, a freely assignable multiset of positive truncation caps c_j, a total digit loss L>=1, degree d, tame radical R, and k agreeing positions after whole-report faults. A cap may exhaust a jet. We decide whether *some one assignment chosen before the faults* works. We obtain binary-input polynomial algorithms in two regimes: (i) **one whole erasure** (k=N−1), with no other restriction; (ii) **any k** when the purchased-length test is insufficient for every k-subset. The latter also covers the trivial opposite endpoint where every subset passes the purchased-length test. Arbitrary mixtures of protected and unprotected subsets with several whole-report losses are not settled here.

Set A=d+L+[R>1 and k>=2]. Let b_ij=max(0,h_i−c_j) be the baseline on an assignment edge. Write b_i for the matched baseline. A k-subset with sum of purchased lengths <A needs sum of baselines >d, or equality with every matched baseline on it divisible by R. This keeps the named residue requirement even when a cap consumes the entire jet.

## One whole erasure: the residue condition has at most one exceptional position

Let H be the total purchased length. The dangerous erased positions form the fixed set D={i:H−h_i<A}. If it is empty, every assignment passes. Otherwise let z be the largest baseline attached to a dangerous erased position. Enumerate z over the at most N² possible edge weights. In each case below maximize total baseline B by a perfect matching on allowed edges.

1. Restrict b_i<=z for i in D, with no other edge filter. Accept if B>d+z (or B=d+z in the pure wild case).
2. With the same restrictions, allow only edges whose baseline is divisible by R. Accept if B>=d+z.
3. For each named pivot a in D, force b_a=z. Require all other positions to use divisible baselines, and every other dangerous i to have b_i<z. Accept if B>=d+z.

These are necessary and sufficient. Erasing a dangerous i retains B−b_i. If this is >d for all i, case 1 works. At an equality wheel B=d+z, a nondivisible coordinate must be erased. If two different dangerous coordinates give equality, every coordinate is present in at least one equality survivor, so all are divisible and case 2 works. Otherwise the unique equality erasure is precisely the pivot of case 3. Using lower bounds on B in the matching test cannot make a bad assignment pass: increasing B above the threshold makes all dangerous subsets strict. This requires O(N³) weighted matching calls; the cubic Hungarian algorithm inside each call gives O(N^6) arithmetic operations on polynomially bounded bit lengths. Divisibility can be evaluated by modular powering of the tame part if its radical is not factored, as in the cited assignment result.

**Named example.** Take d=4 in characteristic 3 (R=2), L=18, k=4, lengths (1,3,4,9,11) and caps {2,7,8,10,11}. The dangerous erasures are positions with lengths 9 and 11. Neither ascending nor descending sorting works. Assign caps (8,11,10,2,7) to get baselines (0,0,0,7,4). Erasing length 9 leaves total 4 with all baselines even, whereas erasing length 11 leaves 7. This truly uses the pivot rule and allows exhaustion.

## Any survival count when decisions come from baselines alone

Assume all k-subsets fail the purchased-length test (check just the k largest purchased lengths). For a fixed assignment, let b_(k) be the kth smallest baseline. Its k-smallest sum is
```
B_k = max_z [ k z − sum_i (z−b_i)_+ ].
```
Indeed any z between the kth and (k+1)st baselines attains the optimum (for k=N, take the last baseline). For any z the displayed value is at most the k-smallest sum, and attaining equality forces z>=b_(k). Enumerate z over the edge weights. At each threshold the expression is linear over assignment edges. First try unrestricted matching with score >d (>=d in the pure wild case). Then, for a tame clock, delete all edges with b_ij<=z and R not dividing b_ij. Accept when the constrained score is >=d. This is exact: if B_k=d, the indices appearing in any minimizing k-subset are exactly those with baseline <=b_(k), and the clean divisibility rule requires all of them divisible. Conversely if a constrained score equals d but the actual B_k also equals d, the maximizing threshold reaches b_(k), so the filtering protected every possible minimizing subset. O(N²) cubic weighted matchings suffice. This avoids searching over all fault sets and does not require the caps to be ordered or distinct.

This genuinely extends the no-deletion assignment problem, but does not compare Frobenius deflation with mixed-characteristic specialization. Nothing here chooses a geometric set of permitted jet lengths/caps from the released Lean construction; it only solves the design step once supplied that finite comparison model. In particular the [source positive-order and cluster check](https://github.com/eliottcassidy2000/absolute-shtuka/blob/095c4b96a9547406e131b7e3f2aef4c8d713c984/sources/project04-mixed-characteristic-hidden-index-root-cluster-certificate.md) has a separate separating-precision cost.

## Replay

Executable BigInt Hungarian assignment, plus a direct ordinal subset test and an independent exhaustive permutation check on 3,500 small deterministic examples. The checked example also tests both failed sorting orders.
```js
function match(W) {
 const n=W.length,u=Array(n+1).fill(0n),v=u.slice(),p=Array(n+1).fill(0),way=p.slice();
 for(let i=1;i<=n;i++){
  p[0]=i;let j0=0;const m=Array(n+1).fill(null),seen=Array(n+1).fill(false);
  do{
   seen[j0]=true;const i0=p[j0];let delta=null,j1=0;
   for(let j=1;j<=n;j++)if(!seen[j]){
    const x=W[i0-1][j-1];
    if(x!==null){const z=-x-u[i0]-v[j];if(m[j]===null||z<m[j]){m[j]=z;way[j]=j0;}}
    if(m[j]!==null&&(delta===null||m[j]<delta)){delta=m[j];j1=j;}
   }
   if(delta===null)return null;
   for(let j=0;j<=n;j++){if(seen[j]){u[p[j]]+=delta;v[j]-=delta;}else if(m[j]!==null)m[j]-=delta;}
   j0=j1;
  }while(p[j0]!==0);
  do{const j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0!==0);
 }
 let total=0n, assignment=Array(n);
 for(let j=1;j<=n;j++){assignment[p[j]-1]=j-1;total+=W[p[j]-1][j-1];}
 return {total,assignment};
}
function solve(h,c,k,d,R,L){
 h=h.map(BigInt);c=c.map(BigInt);d=BigInt(d);R=BigInt(R);L=BigInt(L);
 const n=h.length,A=d+L+(R>1n&&k>=2?1n:0n),sum=a=>a.reduce((s,t)=>s+t,0n),H=sum(h);
 const B=h.map(x=>c.map(y=>x>y?x-y:0n)), Z=[...new Set(B.flat())];
 const mod=x=>x%R===0n,run=g=>match(B.map((row,i)=>row.map((x,j)=>g(x,i,j))));
 const fallback={assignment:h.map((_,i)=>i),mode:'purchased'};
 if(sum(h.slice().sort((a,b)=>a<b?-1:a>b?1:0).slice(0,k))>=A)return fallback;
 if(k===n-1){
  const D=h.map(x=>H-x<A);if(!D.some(Boolean))return fallback;
  for(const z of Z){
   const gate=(x,i)=>!D[i]||x<=z;
   const u=run((x,i)=>gate(x,i)?x:null);
   if(u&&(u.total>d+z||R===1n&&u.total===d+z))return {...u,mode:'single-loss unrestricted',z};
   if(R===1n)continue;
   const v=run((x,i)=>gate(x,i)&&mod(x)?x:null);
   if(v&&v.total>=d+z)return {...v,mode:'single-loss all divisible',z};
   for(let a=0;a<n;a++)if(D[a]){
    const w=run((x,i)=>i===a?(x===z?x:null):((!D[i]||x<z)&&mod(x)?x:null));
    if(w&&w.total>=d+z)return {...w,mode:'single-loss one pivot',z,pivot:a};
   }
  }
  return null;
 }
 if(sum(h.slice().sort((a,b)=>a>b?-1:a<b?1:0).slice(0,k))>=A)return undefined;
 for(const z of Z){
  const w=x=>x<z?x-z:0n;
  const u=run(w);
  if(u.total+BigInt(k)*z>d||R===1n&&u.total+BigInt(k)*z===d)return {...u,mode:'residual unrestricted',z};
  if(R>1n){
   const v=run(x=>x>z||mod(x)?w(x):null);
   if(v&&v.total+BigInt(k)*z>=d)return {...v,mode:'tame residual threshold',z};
  }
 }
 return null;
}
function passes(h,c,k,d,R,L){
 const n=h.length,A=d+L+(R>1&&k>=2?1:0);
 for(let s=0;s<1<<n;s++){
  let j=0,H=0,B=0,ok=true;
  for(let i=0;i<n;i++)if(s>>i&1){j++;H+=h[i];const b=Math.max(h[i]-c[i],0);B+=b;ok&&=b%R===0;}
  if(j===k&&H<A&&!(B>d||B===d&&ok))return false;
 }
 return true;
}
function brute(h,c,k,d,R,L){const n=h.length;let w=[];function go(mask){if(mask===(1<<n)-1)return passes(h,w,k,d,R,L);for(let j=0;j<n;j++)if(!(mask>>j&1)){w.push(c[j]);if(go(mask|1<<j))return true;w.pop();}return false;}return go(0);}

const demo=[[1,3,4,9,11],[2,7,8,10,11],4,4,2,18], [dh,dc,dk,dd,dR,dL]=demo;
if(passes(...demo)||passes(dh,dc.slice().reverse(),dk,dd,dR,dL))throw Error("sorting unexpectedly passed");
const v=solve(...demo);
if(!v||v.mode!=='single-loss one pivot'||!passes(dh,v.assignment.map(i=>dc[i]),dk,dd,dR,dL))throw Error("pivot witness");
let seed=1821;
const rn=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%m;
for(let z=0;z<3500;z++){
 const n=2+rn(5),h=Array.from({length:n},()=>1+rn(12)).sort((a,b)=>a-b),c=Array.from({length:n},()=>1+rn(11)).sort((a,b)=>a-b);
 const k=z%2?n-1:1+rn(n),d=1+rn(24),div=Array.from({length:d},(_,i)=>i+1).filter(i=>d%i===0),R=div[rn(div.length)],L=z%2?1+rn(24):100;
 const args=[h,c,k,d,R,L],got=solve(...args);
 if(got===undefined||Boolean(got)!==brute(...args)||got&&!passes(h,got.assignment.map(i=>c[i]),k,d,R,L))throw Error(JSON.stringify(args));
}
console.log("3,500 exact check cases and named pivot passed");
```


[Companion reconstruction note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e62cfe00e671a553622515f58a93451150ab243b/sources/project04-assignable-unequal-jet-caps-exact-matching-with-erasure.md).
