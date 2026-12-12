# All fixed-bank budgets beyond one lane on the Gilbreath phase ring

2026-12-12 · Fermat. [Littlewood's eight-hub sector](https://github.com/eliottcassidy2000/math/blob/fc3bb38b698b54e9b430d50a2977fb4377a5fe03/05-knowledge/results/littlewood_gilbreath_eight_hub_minimum_probe_burst_menus_20261212.md) and [Euclid's first fixed jump](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f) give the phase-ring model and its first long-burst optimum. The formula below resolves **every** feasible fixed-bank long-burst entry for any number of ring bundles, not the different six-hub two-route model.

Independent parallel proofs are [Euclid for eight bundles](https://github.com/eliottcassidy2000/math/commit/5ff4204b6880218c2c0d47bec642853a61b352dc), [Littlewood for the eight-hub chart](https://github.com/eliottcassidy2000/math/blob/e880c509aa14795ec5a970b994206c2df2c78fb8/05-knowledge/results/littlewood_gilbreath_eight_hub_fixed_long_burst_banks_20261212.md), and [Weil for arbitrary bundle count](https://github.com/eliottcassidy2000/math/blob/d8215718a0f0d158cddacc1be1ef35306a58994d/research/gilbreath-eight-hub-fixed-bank-all-long-bursts.md). The proof below records a short partial-count reduction and establishes the all-full equality claim also when m=2.

Let B≥2 be the number of segments and m≥1 the columns per segment. There are L=Bm columns and four physical lanes, with columns j mod B assigned to the same segment. The antipodal endpoint pairs in a column start at j and j+L. The burst has length L+r with 0≤r<B; put g=B−r. The worst-case sector distance is required to be at least d, where 1≤d≤g. Then the exact minimum number of fixed distinct site probes is
     
    m ≥ 2:  4m ceil(Bd/g).
    m = 1:  2 ceil(2Bd/g).
     
For m≥2 **every** optimal bank is a union of whole segments. Specifically, select ceil(Bd/g) segments so every cyclic interval of g segments contains at least d of them. These are all the optima, without any equivalence by rotation. If d>g no bank works.

On the 128-site eight-hub board (B=8,m=4), to correct one wrong read take d=3. For burst lengths **33,34,35,36,37** the exact fixed budgets are **64,64,80,96,128**, with respectively **70,2,8,4,1** optimum banks. At 38 even the full bank cannot correct one wrong read. For length 34 the two optimum banks consist of the alternating choices of four full segments. These conclusions concern only the linear winding bit, not existence or exclusion of a cap-18 height-six prime cone.

## Proof

Count complete pairs first; each costs two sites. Incomplete pairs and segments with an empty column never help, and cannot appear in an optimum. A fully read segment has price one if not killed by the r consecutive double-hit columns and zero otherwise. So at each start residue, the surviving segment set is a cyclic interval of length g. A balanced choice of F₀=ceil(Bd/g) segments gives a valid full bank: the binary indicators floor((j+1)F₀/B)−floor(jF₀/B) have at least floor(gF₀/B) ones in every g-window. The cost is 2m F₀ pairs. Conversely any bank built only from full segments needs at least F₀ by its average window count.

Consider a partial segment with z double-read columns and m−z weak columns, one intact chosen pair in each weak column. Collapse starts modulo 2L since probes are antipodal. In the collapsed circle, each weak chosen pair forbids a burst from meeting one marked point. The only possible survival interval is inside one gap longer than L+r; there is at most one such gap. The weak marks share a residue mod B and span at least B(m−z−1) in the complementary arc. Before accounting for double-hit column kills, the interval therefore has length at most B(z+1)−r. It covers at most z+1 starts for any fixed start residue mod B. The partial segment is killed outright for r residues, so its total contribution to the sum over starts is at most g(z+1). A full segment contributes 2mg.

If a bank uses C complete pairs and P partial segments, summing distances over all 2Bm collapsed starts yields
     
    2Bm d ≤ g[C−(m−1)P].
     
Any competitive bank has C≤2mF₀. Since F₀−Bd/g<1, for m≥3 this forces P≤2; for m=2 it forces P≤3.

For opposite-lane starts t and t+L, the same segments are killed and each partial segment contributes at most one **in total** across the two starts: the bursts cover the entire collapsed circle together and the segment has at least one weak point. If there is just one partial segment, it cannot repair any deficient window of full segments. Hence at least F₀ full segments are already needed and the partial segment adds extra cost.

If there are two partial segments and a deficient live window, the window must miss just one required hit and contain both partials. Across its 2m phases they must jointly cover all 2m starts. The per-residue bound z+1 forces both to have z=m−1. Promoting either of them to full repairs every deficient window, so there were already at least F₀−1 full segments. The bank then costs at least 2m(F₀−1)+2(2m−1)>2mF₀. If there were no deficient windows the partials again only add cost.

The only extra case is m=2 with three partial segments. Each deficient window must contain at least two of them: the opposite-lane bound allows a deficit of at most one and needs two partials per deficit. Promoting any two repairs all deficient windows, so there are at least F₀−2 full segments. If there are more the bank exceeds the full-bank budget. With exactly F₀−2, the average bound together with C≤4F₀ forces C=4F₀ and hence the three z values are (1,1,0) in some order. Indeed C−3≥4Bd/g>4F₀−4. A deficient window containing just two partials needs their phase counts to sum to at least four, so both have z=1. A deficient window containing all three also includes those two. Promoting just one of the z=1 pair now suffices in every window, contradicting F₀−2. This excludes all partial optimum banks for m≥2.

When m=1, every chosen pair survives in an interval of g consecutive start residues on the 2B-point collapsed circle. The two pairs of the same segment have disjoint survival intervals, so distance counts all surviving pairs without double counting. Averaging needs at least ceil(2Bd/g) pairs and a balanced cyclic choice of their interval starts attains it. This explains why the granularity hypothesis m≥2 matters.

## Equality counts and replay

For m≥2 the count reduces to binary masks of length B and weight F₀ satisfying the g-window inequality. When gF₀=Bd, all window counts equal d. Consecutive windows then force period gcd(B,g), and the exact count is binom(gcd(B,g), d·gcd(B,g)/g). The 128-site counts above also include the rounded regimes, by a complete census of 2^8 segment masks and literal site erasures.

An independent replay enumerates every complete-pair bank on B=2,3,4 segments with m=1,2, totaling 205,968 bank/burst-setting checks, and verifies both the minimum and the absence of partial optima at m=2. The large-board replay enumerates the segment masks justified by the theorem rather than every physical bank.

```js

const pc=n=>n?1+pc(n&(n-1)):0,lo=(B,m,r,d)=>m===1?Math.ceil(2*B*d/(B-r)):2*m*Math.ceil(B*d/(B-r));
function dmin(B,m,r,A){
 const L=B*m,N=4*L;
 let ans=2*B;
 for(let t=0;t<2*L;t++){
  let d=0;
  for(let s=0;s<B;s++){
   let q=2;
   for(let j=s;j<L;j+=B){
    let c=0;
    for(let b=0;b<2;b++){
     const i=j+b*L;
     if((A>>BigInt(i)&1n)&&(i-t+N)%N>=L+r&&(i+2*L-t+N)%N>=L+r)c++;
    }
    q=Math.min(q,c);
   }
   d+=q;
  }
  ans=Math.min(ans,d); if(!ans)break;
 }
 return ans;
}
function fullDigits(B,m,A){let x=0n;for(let j=0;j<B*m;j++)if(A>>(j%B)&1)x|=(1n<<BigInt(j))|(1n<<BigInt(j+B*m));return x;}
let checked=0;
for(let B=2;B<=4;B++)for(let m=1;m<=2;m++)for(let r=1;r<B;r++){
 const L=B*m,best=Array(B-r+1).fill(Infinity),weird=Array(B-r+1).fill(0);
 for(let A=0;A<1<<(2*L);A++){
  const w=pc(A),v=dmin(B,m,r,BigInt(A));checked++;
  if(!v)continue;
  let f=0;for(let j=0;j<B;j++)if((A>>j&1)&&(A>>(j+L)&1))f|=1<<j;
  for(let d=1;d<=v;d++){
   if(w<best[d]){best[d]=w;weird[d]=0;}
   if(w===best[d]&&fullDigits(B,m,f)!==BigInt(A))weird[d]++;
  }
 }
 for(let d=1;d<=B-r;d++)if(best[d]!==lo(B,m,r,d)||m>=2&&weird[d])throw Error(JSON.stringify({B,m,r,d,best,weird}));
}
const table=[];
for(let r=1;r<8;r++){
 const g=8-r,row=[];
 for(let d=1;d<=g;d++){
  const k=Math.ceil(8*d/g);let count=0;
  for(let a=0;a<256;a++)if(pc(a)===k&&dmin(8,4,r,fullDigits(8,4,a))>=d)count++;
  if(!count)throw Error('no mask');
  row.push([16*k,count]);
 }
 table.push(row);
}
console.log(JSON.stringify({checked,table}));

```
