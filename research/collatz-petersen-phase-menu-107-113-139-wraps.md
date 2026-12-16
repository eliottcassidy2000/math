# A full Petersen bank and fifteen raw reads at 82 wraps

The [144-wrap quarter-phase bank](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) separates two objectives: realizing all fifteen exact contrast supports with calibrations in one square, and decoding the raw word from as few cells as possible. A wider coefficient assignment makes the two objectives coincide at **82 wraps** on both actual distance-12 rails. Earlier witnesses from the same search are retained for comparison:

| Square wrap cap | Phase denominator | Extra calibration cells needed after the 15 raw edge cells | Raw reads for exact hidden order, one wrong cell |
|---:|---:|---:|---:|
| 82 | 4 | 0 | 15 |
| 107 | 2 | 2 | 17 |
| 113 | 2 | 1 | 16 |
| 139 | 3 | 0 | 15 |

Every bank has all 15 exact contrast supports, plus their 15 paired calibrations, in the same square, with distinct products. The 82- and 139-wrap banks need **none of the calibrations** for order recovery: the raw fifteen-word code already has distance at least three. This does **not** turn each raw bit into a known-baseline incidence bit. The three read counts are exact only if the fifteen raw edge cells are pinned. The square caps are upper bounds, not claimed optimal.

## Construction

Use coefficient vector a and denominator q from the replay. Let J be the phase for the plus rail and use 1536q−J on the minus rail. For an edge i–j set L=lcm(a_i,a_j), and write l=L/q. Edge admissibility is the integral requirement q divides L and no a_h with h off that edge divides L. All L are distinct. In the degree-search algorithm this condition is imposed at each edge before any baseline optimization; the number of coefficients divisible by q is not, by itself, the relevant constraint for composite q.

Set H=1536q, ell=max(l), U=H·ell·T+J, V=H·T+1, N=UV. Let d_i be the representative of a_i J−q r modulo H. We require 0<d_i<12q. The two rails reflect by d_i ↦ 12q−d_i. Then m_i=(a_iN−d_i)/q is an integer in residue r and m_i+12 is its real merger rival. Use cells (U,lV) and (U−1,l(V+1)). On edge m_i and its rival give opposite quotient bits for the first product; off-edge quotients agree. For the second product the lower quotients remain unchanged and the upper quotients equal them, for all large T. As in the quarter-phase construction, its displacement is positive, unbounded, and o(N), which is enough to cross the fixed gap at precisely the marked endpoints. With R=max(U,ell(V+1)), the full square ratio tends to max(L)/min(a). The displayed caps are the floors, and each limit is strictly below its next integer.

There is a useful exact separation of the geometric search from the decoder. The lower-order raw bit of edge e at site h equals floor(L_e/a_h) modulo two even when h is incident. The upper bit toggles exactly if h is incident. Thus one can score the 20 raw words **before** factoring any product, and this score is the same on both rails. In the 107-wrap bank the only deficient pairs are (3,12) at distance two and (8,13) at distance one, indexing the lower orders first; calibration cells 0 and 6 fix both. In the 113-wrap bank the only deficient pair is (0,15) at distance two, fixed by calibration 1. For 82 and 139 all 190 pairs already have distance ≥3. For the 82-wrap witness max(L)/min(a)=3648/44; its multiples-of-four coefficients form a seven-vertex cover. The paired-cell correction is available in that same square even though the raw decoder does not use it.

## Exact replay
```js
const E=[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]];
const cases=[[3,1843,[23,33,28,93,48,123,108,63,78,38],139,0,0],[2,983,[85,110,285,360,160,310,260,210,135,185],113,1,2],[2,1843,[17,22,42,57,32,92,27,52,72,62],107,2,65],[4,4915,[44,69,84,114,144,124,184,54,64,104],82,0,0]];
const gcd=(a,b)=>b?gcd(b,a%b):a,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(const [q,j,a,w,minExtra,fix] of cases){
 const L=E.map(([i,h])=>a[i]*a[h]/gcd(a[i],a[h]));
 if(new Set(L).size!==15||L.some((x,k)=>x%q||a.some((z,i)=>!E[k].includes(i)&&x%z===0)))throw Error("support");
 if(!a.some(x=>gcd(x,q)===1))throw Error("genuine phase");
 const l=L.map(x=>BigInt(x/q)), ell=l.reduce((x,y)=>x>y?x:y);
 for(const [r,J] of [[297,j],[1227,1536*q-j]]){
  const H=BigInt(1536*q), u=H*ell*1000n+BigInt(J),v=H*1000n+1n,N=u*v;
  const d=a.map(x=>(x*J-q*r+10*q*1536)%(q*1536));
  if(d.some(x=>x<=0||x>=12*q))throw Error("gap");
  const m=a.map((x,i)=>(BigInt(x)*N-BigInt(d[i]))/BigInt(q));
  if(m.some(x=>x%1536n!==BigInt(r)))throw Error("rail");
  const pp=l.map(x=>x*N),cc=l.map(x=>x*(u-1n)*(v+1n));
  const R=u>ell*(v+1n)?u:ell*(v+1n),M=m.reduce((x,y)=>x<y?x:y);
  if(R>=M||R*R/M!==BigInt(w)||new Set([...pp,...cc]).size!==30)throw Error("square");
  pp.forEach((p,k)=>m.forEach((x,i)=>{
   const hit=BigInt(E[k].includes(i)),z=cc[k];
   if(p/x-p/(x+12n)!==hit||p/x!==z/x||z/x!==z/(x+12n))throw Error("raw");
  }));
  const words=P=>m.concat(m.map(x=>x+12n)).map(x=>P.reduce((s,p,k)=>s|(Number(p/x%2n)<<k),0));
  const W=words(pp),C=words(cc);let largestDeficit=0;
  for(let i=0;i<20;i++)for(let j=i+1;j<20;j++){
   const h=pop(W[i]^W[j]);
   if(h+pop((C[i]^C[j])&fix)<3)throw Error("distance");
   largestDeficit=Math.max(largestDeficit,3-h);
  }
  if(pop(fix)!==minExtra||Math.max(largestDeficit,0)!==minExtra)throw Error("pinned lower bound");
 }
}
```
