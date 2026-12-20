# Two missing prime reports: exact fixed-start edge frontiers

At six fixed consecutive-prime runs, two missing prime reports can always be reduced to at most **one** uncertified skipped odd address, but not to zero. At the cap-seven nine-run beginning at 591,027,781,433, the least cutoff that leaves at most three unresolved is **446,733,017**. The ordinary no-erasure cutoff **334,177** leaves four under the unique worst pair {3,7}: offsets +40, +44, +58, +86.

## Exact edge ledger

For one fixed prime start and a cutoff P, let U count unreported holes, s(a) count holes with exactly {a} as their reporting primes, and e(a,b) count holes reported by exactly {a,b}. The worst number of unresolved holes after up to two distinct prime erasures is

    U + max_{a≠b} [s(a)+s(b)+e(a,b)].

Include two dummy reports so that smaller erasures are allowed. Proof: a hole is uncertified exactly when every one of its reports belongs to the erased set. Reports of size ≥3 cannot be lost. This also proves the ledger computes the optimum over all banks contained in the cutoff: adding a report can never worsen any erasure outcome. The exact maximum needs only the sum of the two largest singleton buckets and the values on edges of nonzero weight. More generally, r erasures maximize the sum of weights of all hyperedges contained in an r-set; dropping the names or treating independent losses separately can change that maximum. Even at unlimited cutoff two distinct divisors on one hole do not suffice for two-erasure coverage.

This specializes the [named edge-union guard mechanism](https://github.com/eliottcassidy2000/math/blob/88c49df3f160c252d78ca4d0bf113b026e9efacb/research/hadamard-gilbreath-spare-primes-edge-union-theorem.md), retaining charges on vertices and pairs and computing the *cutoff* rather than choosing a CRT phase. The [one-deletion fixed-start ledger](https://github.com/eliottcassidy2000/math/blob/37a66737df9fbd10eed4e5eae6b93818ac8ee94f/research/weil-gilbreath-actual-guard-cutoff-versus-unresolved-holes.md) is its rank-one case. Two other scoped transfers: [named broadcast thinning](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md) explains why shuffled marginals cannot answer deletions of specific names, and the [QR occupied-port joins](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md) suggest testing low-intersection layers together. Unlike the QR criterion, this ledger is sufficient as well as necessary, because all reports are direct divisors of actual skipped integers.

## Exact cutoffs

A dash means impossible at any cutoff. Each row describes a finite fixed window, not an upper bound on the length of actual prime runs or on Gilbreath's infinite wall.

| Start | b=0 | b=1 | b=2 | b=3 | b=4 | b=5 | b=6 | b=7 | b=8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 456,792,191 | — | 152,264,093 | 152,264,089 | 15,751,457 | 10,663 | 1,481 | 389 | 331 | 193 |
| 4,771,759,919 | — | 954,351,991 | 227,226,667 | 39,409 | 2,687 | 1,103 | 587 | 337 | 193 |
| 591,027,781,433 | — | 84,432,540,217 | 65,669,753,497 | 446,733,017 | 334,177 | 35,069 | 34,319 | 11,027 | 5,521 |
| 1,311,466,727 | — | 62,450,797 | 4,093 | 3,407 | 2,693 | 1,201 | 269 | 223 | 131 |
| 5,658,477,233 | — | 808,353,899 | 17,839 | 5,927 | 1,987 | 787 | 293 | 239 | 199 |
| 4,034,348,767 | — | 1,344,782,927 | 448,260,979 | 53,629 | 25,759 | 6,011 | 5,297 | 577 | 53 |

## Replay

Exact trial division checks marked primes and every omitted odd address. At each factor cutoff the sparse ledger is compared with literal erasure of every pair. Run as JavaScript.

```js
const R=(()=>{
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 const primes=[...new Set(Q.flat())].sort((a,b)=>a-b);
 function loss(L,P){
  const single=new Map(),double=new Map();let u=0;
  for(const a of L)if(!a.length)u++;else if(a.length===1)single.set(a[0],(single.get(a[0])||0)+1);else if(a.length===2)double.set(a.join(),(double.get(a.join())||0)+1);
  let m=0,witness=[];
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
   const a=P[i],b=P[j],v=(single.get(a)||0)+(single.get(b)||0)+(double.get([a,b].join())||0);
   if(v>m){m=v;witness=[]}if(v===m)witness.push([a,b]);
  }
  return {w:u+m,u,m,witness};
 }
 const out=[];
 for(let p of [1,...primes]){
  const L=Q.map(row=>row.filter(x=>x<=p)),P=[...primes.filter(x=>x<=p),Infinity,-Infinity];
  const r=loss(L,P);
  let brute=r.u;
  for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
   const a=P[i],b=P[j],k=L.filter(l=>l.every(x=>x===a||x===b)).length;brute=Math.max(brute,k);}
  if(brute!==r.w)throw Error("mismatch");
  out.push({p,...r});
 }
 const cut=Array.from({length:9},(_,b)=>out.find(r=>r.w<=b)?.p??null);
 return {n,cut,floor:out.at(-1).w,floorPairs:out.at(-1).witness,record:out.find(x=>x.p===334177)};
}
return A.map(x=>frontier(...x));
})();
const expected=[[null,152264093,152264089,15751457,10663,1481,389,331,193],[null,954351991,227226667,39409,2687,1103,587,337,193],[null,84432540217,65669753497,446733017,334177,35069,34319,11027,5521],[null,62450797,4093,3407,2693,1201,269,223,131],[null,808353899,17839,5927,1987,787,293,239,199],[null,1344782927,448260979,53629,25759,6011,5297,577,53]];
if(JSON.stringify(R.map(x=>x.cut))!==JSON.stringify(expected)||R.some(x=>x.floor!==1)||
   JSON.stringify(R[2].record.witness)!=="[[3,7]]")throw Error("frontier");
console.log(R);
```
