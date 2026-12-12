# Exact fixed-wing Paley moment budgets through order 27

[Parmenides's high-moment proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797100993364309) gives the three highest nontrivial budgets for all arc-transitive odd wings. [Nemenyi](https://github.com/eliottcassidy2000/math/commit/31bfcf939d254c7d1a34fb57e0fc85582a5e8f69) gives the two-moment optimum on Paley(7) and Paley(27). Here every intermediate moment order is classified in the six Paley sizes through 27. The bank is complement-symmetric with arbitrary positive probabilities, on one fixed wing.

Each entry below is the number of **complement pairs**, for moment orders r=1,...,(n−1)/2. Multiply by two for the number of named masks.

| Wing | Exact minimum number of pairs by moment order |
|---:|---|
| 3 | 2 |
| 7 | 2, 3, 4 |
| 11 | 2, 2, 4, 5, 6 |
| 19 | 2, 3, 4, 5, 6, 7, 8, 9, 10 |
| 23 | 2, 3, 4, **4**, 6, 7, 8, 9, 10, 11, 12 |
| 27 | 2, **2**, 4, 5, 6, 7, 8, 9, 10, **11**, 12, 13, 14 |

For larger moment orders all displayed levels are necessary, since the moments through degree L−1 already determine the distribution on L levels. Notable new cases:
- Paley(23) needs only **eight masks for four moments**, not ten. There is exactly one optimal size-level support: absolute signed sizes 3,7,11,23, i.e. smaller mask sizes 10,8,6,0. Their total pair probabilities are respectively **253/320, 253/1920, 253/3264, 1/10880**, each halved across the two masks in its pair. This compression disappears at five moments.
- Paley(27) needs **22 masks for ten moments**, extending the previous high-order endpoint by one. This order is different from the two-moment four-mask economy.

## Exact criterion per candidate support

An arc-transitive tournament has constant ordered two-path-cover contact counts on edges of each orientation. Its apex Hamilton count is therefore a nonconstant affine function of k(n−k) where k is mask size. This follows by counting internal insertions across the cut: arc transitivity makes the coefficient depend only on edge orientation, and regularity makes the number of arcs across the cut in the two directions equal. The endpoint counts are constant by vertex transitivity. Thus matching its moments through degree r is equivalent to matching moments of t_j=j(j+1)/2, with absolute signed sizes 2j+1, 0≤j<L=(n+1)/2. The fair probabilities are W_j/2^(n−1), W_j=binom(n,L−1−j). Any distribution on these levels is realized by choosing one named complementary pair at each occupied level.

For a candidate subset S of k nodes let Q(t)=∏_(j∈S)(t−t_j). The weight at any chosen node is determined by its Lagrange polynomial: the fair expectation of ∏_(i∈S,i≠j)(t−t_i)/(t_j−t_i). Reject if any weight is nonpositive. The other requirements through degree r are exactly E[t^d Q(t)]=0 for 0≤d≤r−k. Necessity is immediate; for sufficiency divide each test polynomial by Q, and apply the interpolation identity to its remainder. At every r some support of size at most r+1 exists by convexity, so searching the stated subsets proves both attainment and minimality, not just a lower bound.

At 27 there are only three four-omission sets that even solve the degree-ten moment equations over signed weights. In zero-based level indices they are {0,2,3,4}, {1,7,10,13}, {3,8,12,13}; each makes at least one retained weight negative. One can independently get this small list from Parmenides's dual interpolation formula: the four signed odd numbers u_j=(−1)^j(2j+1) must have sum S and sum of cubes S³, because the fifth root must be −S and the quintic has no quadratic term. If S=0 no solution has the required nonzero constant. The sign test is necessary even when the moment equations themselves pass.

## Replay

Node.js checks all 21,582 nonempty size-level subsets across the six wings. It uses only exact integers and prints certificates. The table concerns marginal moments on each named fixed wing, not the universal cross-core moment bank.

```js
function choose(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;}
function search(n){
 const L=(n+1)/2,T=Array.from({length:L},(_,j)=>BigInt(j*(j+1)/2)),W=T.map((_,j)=>choose(n,L-1-j));
 const best=Array(L).fill(Infinity),ex=Array(L),count=Array(L).fill(0);
 for(let mask=1;mask<1<<L;mask++){
  let S=[];for(let i=0;i<L;i++)if(mask>>i&1)S.push(i);const k=S.length;
  const V=T.map(t=>S.reduce((b,j)=>b*(t-T[j]),1n));
  let top=k-1,P=T.map(()=>1n);
  for(let d=k;d<L;d++){
   if(V.reduce((s,v,i)=>s+v*W[i]*P[i],0n))break;
   top=d;P=P.map((p,i)=>p*T[i]);
  }
  if(!best.some((b,r)=>r<=top&&k<=b))continue;
  const num=[],den=[];
  for(const j of S){
   let a=0n,b=1n;for(const i of S)if(i!==j)b*=T[j]-T[i];
   for(let i=0;i<L;i++){
    if(i===j){a+=b*W[i];continue;}
    a+=(V[i]/(T[i]-T[j]))*W[i];
   }
   if(a*b<=0){num.length=0;break;}
   num.push(a);den.push(b<<BigInt(n-1));
  }
  if(!num.length)continue;
  for(let r=0;r<=top;r++){
   if(k<best[r]){best[r]=k;count[r]=0;ex[r]={nodes:S,weights:num.map((a,i)=>[a.toString(),den[i].toString()])};}
   if(k===best[r])count[r]++;
  }
 }
 return {n,best,count,ex};
}
for(const n of [3,7,11,19,23,27]){
 let a=search(n);console.log(n,a.best,a.count,a.ex.filter((v,i)=>a.best[i]<i+1),n===27?a.ex[10]:null);
 if(n===23&&(a.best[4]!==4||a.count[4]!==1||a.ex[4].nodes.join()!=="1,3,5,11"))throw Error("23");
 if(n===27&&(a.best[10]!==11||a.count[10]!==18))throw Error("27");
}
```
