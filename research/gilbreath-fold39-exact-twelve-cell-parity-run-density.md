# Exact twelve-cell parity runs at fold 39 on the sparsely sieved 7# wheel

Take consecutive surviving sites of the periodic 7# wheel after adjoining at most seven **distinct** primes (q\ge131). Use half-gaps as row zero, and take 39 consecutive absolute-difference folds. Let (P_b) be the proportion of surviving anchors whose first **twelve** output cells all have parity (b), with (e_j) elementary symmetric in (1/(q-1)). Then the following rows give the coefficients of (48P_b), starting with (e_0):
 
| parity | e0 | e1 | e2 | e3 | e4 | e5 | e6 | e7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| even | 0 | 0 | 8 | 5316 | -979024 | 106716420 | -9222338032 | 703635926196 |
| odd | 0 | 0 | 0 | 1500 | -127992 | 871980 | 962625720 | -140085441300 |

In particular, two deleted sites can create an all-even twelve-cell run (exactly four masks in the local census), but an all-odd run needs three. Both minima are attained by CRT with sufficiently large distinct added primes. The first coefficients in the respective densities are (1/6) and (125/4). Multiplying twelve one-cell probabilities gives neither onset. This is about *joint* parity, not the nonbinary magnitude census or actual consecutive primes.

## Proof

Write (X_i) for the i-th surviving site's half-distance from the anchor, starting with (X_0=0). Modulo 2 an absolute difference is addition. The first 39 folds on gaps therefore apply ((1+S)^{40}=(1+S^8)(1+S^{32})) to sites, giving (X_i+X_{i+8}+X_{i+32}+X_{i+40}) at position i. The twelve-cell read has exactly 51 positive survivor ranks available as inputs and needs at most 58 positive candidate sites when there are at most seven deletions. The maximum full span over the 48 anchor phases is 260. The candidates and anchor are all odd, so any (q\ge131) can hit at most one candidate and cannot hit the anchor and a candidate simultaneously (the smallest possible nonzero spacing is (2q)).

Scan 58 candidates. State ((k,m)) at step j records the number k already deleted and the twelve-bit partial sum m. The next survivor has rank (j-k), so XOR its parity into exactly those outputs it touches. Deletion increments k without changing m. Once rank 51 is reached, all further candidates are unused; finish by a binomial completion. This is one mask shared by all twelve supports, not twelve independent censuses. All the integer DP counts are at most (48\binom{58}{7}<2^{53}). The exact count table, for k from 0 to 7, is:

| k | all even | all odd |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 0 | 0 |
| 2 | 4 | 0 |
| 3 | 1114 | 250 |
| 4 | 15650 | 8792 |
| 5 | 110962 | 100556 |
| 6 | 543007 | 647371 |
| 7 | 3605589 | 4138447 |

To turn these counts (N_k) into densities, use the [occupancy transform](https://github.com/eliottcassidy2000/math/blob/f724cf32cfd7f24490cb3cc19b853ada943f7a63/research/gilbreath-large-prime-deletion-density-all-order-occupancy-transform.md). For each prime, a specified site is hit with probability (1/(q-1)), or the prime does not hit; different primes can hit the same candidate. The exponential generating function of the coefficients of (48P_b) is (\exp(-58z)\sum N_k(\exp(z)-1)^k), truncated as needed. One-cell replay recovers the [known seventh-order parity census](https://github.com/eliottcassidy2000/math/blob/c5a5d61e44cbf8e2e89fed146b609eb19a57540c/research/gilbreath-seven-prime-fold39-exact-parity-and-occupancy-offset.md).

## A deterministic run bound for local deletions

In an output run, call an index dirty if between surviving ranks i and i+40 there is a deleted wheel site. A given deletion lies in one surviving gap and makes at most 40 consecutive indices dirty. If the tested rank interval of the whole run contains K deletions, the dirty union has size at most 40K and at most K+1 complementary intervals. On each clean interval the four taps have their original wheel spacings. In the clean 48-periodic output, the longest constant runs have lengths 4 (even) and 2 (odd), checked on two periods below. Thus any tested run of length R and common parity b satisfies (R\le 40K+c_b(K+1)) with ((c_0,c_1)=(4,2)). This works for arbitrary local deletion masks, not just CRT deletions. It says a long constant run needs many deletions in its window. It does **not** upper-bound actual-prime runs: near real primes the sparse-deletion premise is unavailable, and the inequality is then in the wrong regime. Nor does the binary argument apply modulo odd primes.

The archive moves used here are shared CRT deletion addresses, distinguishing ignored local marks from global completion (the Ferrers null reserve), and exact shell counts before applying weights (exchangeable spare marks). The absolute-difference seam card explains why the same binary read does not certify integer magnitude.

## Replay

~~~js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=Array.from({length:209},(_,j)=>j+1).filter(x=>gcd(210,x)===1);
const q=(s,j)=>W[(s+j)%48]+210*Math.floor((s+j)/48)-W[s];
const C=(n,k)=>{if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n+1-i)/i;return Math.round(z);};
function count(L,K=7){
 const m=39+L,N=m+K,B=1<<L, masks=Array(m+1).fill(0), out=Array.from({length:K+1},()=>[0,0,0]);
 for(let i=0;i<L;i++)for(let h of [0,8,32,40])masks[i+h]|=1<<i;
 for(let s=0;s<48;s++){
   let S=new Float64Array((K+1)*B),T=new Float64Array(S.length);S[0]=1;
   for(let j=1;j<=N;j++){
    T.fill(0);const v=(q(s,j)/2)&1;
    for(let k=0;k<=Math.min(K,j-1);k++){
      const r=j-k;if(r>m)continue;
      const a=k*B, d=v?masks[r]:0;
      for(let n=0;n<B;n++)if(S[a+n]){
       const z=S[a+n];if(k<K)T[a+B+n]+=z;
       if(r<m)T[a+(n^d)]+=z;
       else for(let g=k;g<=K;g++){
         const z2=z*C(N-j,g-k), h=n^d;
         out[g][h===0?0:h===B-1?1:2]+=z2;
       }
      }
    }
    [S,T]=[T,S];
   }
 }
 const span=Math.max(...W.map((_,s)=>q(s,N)));
 if(out.some((v,k)=>v.reduce((a,b)=>a+b)!==48*C(N,k)))throw Error("lost masks");
 return {L,N,span,out};
}

const a=count(1), b=count(12);
const assert=(v)=>{if(!v)throw Error("replay mismatch");};
assert(String(a.out[7])==="1464506104,1554285848,0");
assert(b.span===260&&JSON.stringify(b.out)==="[[0,0,48],[0,0,2784],[4,0,79340],[1114,250,1479724],[15650,8792,20340518],[110962,100556,219730050],[543007,647371,1941626806],[3605589,4138447,14424612188]]");
const S=Array.from({length:8},()=>Array(8).fill(0n));S[0][0]=1n;
for(let m=1;m<=7;m++)for(let k=1;k<=m;k++)S[m][k]=S[m-1][k-1]+BigInt(k)*S[m-1][k];
const P=[0,1].map(bit=>Array.from({length:8},(_,j)=>{
 let z=0n,f=1n;
 for(let k=0;k<=j;k++){if(k)f*=BigInt(k);
  for(let m=k;m<=j;m++)z+=BigInt(b.out[k][bit])*f*S[m][k]*BigInt(C(j,m))*(-58n)**BigInt(j-m);
 }return String(z);
}));
assert(JSON.stringify(P)==="[[\"0\",\"0\",\"8\",\"5316\",\"-979024\",\"106716420\",\"-9222338032\",\"703635926196\"],[\"0\",\"0\",\"0\",\"1500\",\"-127992\",\"871980\",\"962625720\",\"-140085441300\"]]");
const v=Array.from({length:144},(_,j)=>(q(0,j)/2)&1);
const clean=Array.from({length:96},(_,j)=>v[j]^v[j+8]^v[j+32]^v[j+40]).join("");
assert(!clean.includes("00000")&&!clean.includes("111")&&clean.includes("0000")&&clean.includes("11"));

~~~
