# The 127 threshold for the twelve-cell constant-parity formula is sharp

This complements the [all-word extension down to prime 127](https://github.com/eliottcassidy2000/math/blob/7a48dcfe9d32dc1510d2a4e69916f5ec5fb0436e/research/gilbreath-twelve-cell-parity-all-words-prime127-cancellation.md). Allow one special prime p in {101,103,107,109,113}, plus at most six distinct ordinary primes ≥137. The exact signed mask counts for the correction to the twelve-cell law at fold 39 are below, before phase averaging and the occupancy transform. Each entry is (even run, odd run). Counts at ordinary sizes 0 and 1 vanish.

| p | 2 | 3 | 4 | 5 | 6 |
|---:|---|---|---|---|---|
| 101 | -82,18 | 62,-348 | 744,-12031 | 65150,-20900 | -139542,391951 |
| 103 | -160,-24 | -1574,-2568 | -9050,-23609 | 30300,-79336 | -44630,69727 |
| 107 | -160,-24 | -1574,-2568 | -9050,-23609 | 30300,-79336 | -44630,69727 |
| 109 | 0,4 | -1406,-846 | -13134,-10526 | 1546,-47344 | 98078,70461 |
| 113 | -160,-14 | -492,-694 | -5720,-7114 | -26262,35564 | -152238,131427 |

For each parity b, write these signed counts as A_k, set L=59, and put e'_j elementary symmetric in the **ordinary prime weights only**. The correction to the full one-hit formula is 1/(48(p−1)) times the sum of e'_j times the coefficient of z^j/j! in
`exp(−59z) Σ A_k (exp(z)−1)^k`.
Thus at p=113 the first correction is already order three, even −(20/3)e'_2/(113−1) and odd −(7/12)e'_2/(113−1). In particular 127 is the least uniform prime cutoff for the unchanged constant-parity formula, since the previous prime 113 fails (take exactly two sufficiently large ordinary primes). The two rows 103 and 107 coincide for these two predicates; this does not imply their whole parity-word laws coincide.

## Why the census suffices

Use 59 candidate sites after the surviving anchor. The maximum ordinary span is below 274, so each ordinary prime can hit at most one candidate (including the anchor). A special prime can hit at most two. For a colliding pair of positive sites use the signed correction E_u E_v−E_u−E_v+I, and for a colliding anchor use I−E_v. The signed correction operators add across distinct residue classes of p. Here E is inclusion of a deleted site, and ordinary hits that coincide with one of the fixed forced deletions are allowed, with that slot still deleted only once.

The mask DP scans only the unforced sites, maintaining the number of ordinary deletions there and the partial twelve-bit parity word. Once survivor rank 51 is placed, finish by choosing any remaining ordinary sites from *all* forced sites and the later unforced sites. Their total is 59−j+f, where f forced sites have already been scanned. This counts all distinct ordinary deletion masks exactly once, including overlaps with the forced set. Each possible signed forced mask is evaluated on the same board, then the exact occupancy transform accounts for ordinary primes targeting the same site. This is an exact periodic sieve computation only.

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:209},(_,j)=>j+1).filter(x=>gcd(210,x)===1);
const site=(s,j)=>W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s];
const N=59,K=6,B=4096,M=51,MASK=Array(M+1).fill(0);
for(let i=0;i<12;i++)for(const h of [0,8,32,40])MASK[i+h]|=1<<i;
const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n+1-i)/i;return Math.round(z);};
function hits(s,p){
 const H=Array.from({length:p},()=>[]);for(let j=0;j<=N;j++)H[site(s,j)%p].push(j);
 return H.filter(x=>x.length>1);
}
function calc(s,F){
 const A=new Set(F), n=F.length;
 let S=new Float64Array((K+1)*B),T=new Float64Array(S.length);S[0]=1;
 const out=Array.from({length:K+1},()=>[0,0]);let f=0;
 for(let j=1;j<=N;j++){
  if(A.has(j)){f++;continue;}
  T.fill(0);const v=(site(s,j)/2)&1;
  for(let k=0;k<=K;k++){
   const r=j-k-f;if(r<=0||r>M)continue;
   const md=v?MASK[r]:0,a=k*B;
   for(let b=0;b<B;b++)if(S[a+b]){
    const z=S[a+b];
    if(k<K)T[a+B+b]+=z;
    if(r<M)T[a+(b^md)]+=z;
    else {
     const x=b^md, p=x===0?0:x===B-1?1:-1;if(p<0)continue;
     // All forced sites, including before j, can be selected among the ordinary reports.
     for(let g=k;g<=K;g++)out[g][p]+=z*C(N-j+f,g-k);
    }
   }
  }
  [S,T]=[T,S];
 }
 return out;
}
function corr(p){
 const out=Array.from({length:K+1},()=>[0,0]);let cnt=[0,0];
 for(let s=0;s<48;s++){
  const memo=new Map();const go=F=>{const k=String(F);if(!memo.has(k))memo.set(k,calc(s,F));return memo.get(k);};
  for(const H of hits(s,p)){
   if(H.length!==2)throw Error("triple");const [u,v]=H;
   const terms=u===0?[[1,[]],[-1,[v]]]:[[1,[u,v]],[-1,[u]],[-1,[v]],[1,[]]];
   cnt[+(u!==0)]++;
   for(const [sign,F] of terms){
    const M=go(F);for(let j=0;j<=K;j++)for(let b=0;b<2;b++)out[j][b]+=sign*M[j][b];
   }
  }
 }
 return {p,cnt,out};
}

const got=[101,103,107,109,113].map(corr).map(x=>x.out);
if(JSON.stringify(got)!=="[[[0,0],[0,0],[-82,18],[62,-348],[744,-12031],[65150,-20900],[-139542,391951]],[[0,0],[0,0],[-160,-24],[-1574,-2568],[-9050,-23609],[30300,-79336],[-44630,69727]],[[0,0],[0,0],[-160,-24],[-1574,-2568],[-9050,-23609],[30300,-79336],[-44630,69727]],[[0,0],[0,0],[0,4],[-1406,-846],[-13134,-10526],[1546,-47344],[98078,70461]],[[0,0],[0,0],[-160,-14],[-492,-694],[-5720,-7114],[-26262,35564],[-152238,131427]]]")throw Error("census mismatch");
~~~
