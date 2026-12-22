# Eleven-event triangle-free stars: the excess stays 14

2026-12-22. The [ten-event bound](https://github.com/eliottcassidy2000/math/commit/d19a97b8999fbb42e78925270e5b0726f84d8ab8) remains sharp at eleven. This is a finite, reproducible combination of analytic pruning and exact finite certificates, not a global Erdős 151 solution.

## Bipartite bases

At most eleven events, pad to eleven. Complete a bipartite precedence graph to K_(a,b), a<=b. For a<=3 the random row insertion tariff is <=rho_a ab<=6. For a=4,b=7 Hardy's [four-row formula](https://github.com/eliottcassidy2000/math/blob/main/research/hardy/2026-12-22-star-mixed-endpoint-four-row-ferrers-tariff.md) gives 7. For 5×6 we exhaust the 2,324,784 unordered multisets of six five-bit masks. The maximum minimum FAS is exactly 7 (witness [1,6,10,13,19,28]). Replay:
```js
const P=[];function perm(a,b){if(!b.length)P.push(a);else for(const x of b)perm([...a,x],b.filter(y=>y!==x))}
perm([],[0,1,2,3,4]);
const D=Array.from({length:32},(_,x)=>P.map(o=>{let w=x.toString(2).replace(/0/g,"").length,s=0,m=0;for(let j of o){s+=(x>>j&1)?1:-1;m=Math.max(m,s)}return w-m}));
let best=0,ex=null,tried=0;
for(let a=0;a<32;a++)for(let b=a;b<32;b++)for(let c=b;c<32;c++)for(let d=c;d<32;d++)for(let e=d;e<32;e++)for(let f=e;f<32;f++){
 let v=Infinity;tried++;
 for(let i=0;i<120;i++){v=Math.min(v,D[a][i]+D[b][i]+D[c][i]+D[d][i]+D[e][i]+D[f][i]);if(v<=best)break}
 if(v>best){best=v;ex=[a,b,c,d,e,f]}
}
if(best!==7||tried!==2324784)throw Error("bad census");
```

## Nonbipartite bases

The [affine neighborhood credit bound](https://github.com/eliottcassidy2000/math/commit/b99455abd62137cae9e1d2cc77129c4007affc3c) holds for degrees <=10 (direct check at 9 and 10). On eleven vertices with E edges it gives FAS <= (67/330)E+16/5, strictly less than 8 for E<=23.

For E>=24, shortest odd cycle must have length five: as in the ten-event proof, for length l>=7 the edge bound l+2(11-l)+floor((11-l)^2/4) is at most 19. Fix its cyclic labels 0..4. Each of the six outsiders has at most two neighbors on the cycle, and these must be independent in C5. Consequently the outsider graph has between seven and nine edges. Enumerate the 775 triangle-free outsider graphs with 7..9 edges and the compatible C5-contact masks, pruning whenever total contacts cannot reach 19−Eout. This leaves exactly 185,350 labeled candidates (duplicates harmless). For each actual graph compute the maximum independent set credit using a vertex include/exclude dynamic program. Exact units 1/1680 suffice. The largest certified upper bound is 26320/(2·1680)=47/6<8. No orientations need to be enumerated. The replay is:
```js
const N=11, L=1680, credit=[0,840,840,1260,1400,1750,1848,2156,2232,2511];
const pc=Array.from({length:1<<15},(_,x)=>x.toString(2).replace(/0/g,"").length);
const pairs=[]; for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
const patterns=[]; for(let m=0;m<32;m++)if(!(m&((m<<1)|(m>>4)))) patterns.push(m);
const adj=Array(N).fill(0), pa=Array(6).fill(0);
function edge(i,j){adj[i]|=1<<j;adj[j]|=1<<i}
for(let i=0;i<5;i++)edge(i,(i+1)%5);
let count=0,outer=0,worst=-Infinity;
function evaluate(E){
 count++;const w=adj.map(a=>credit[pc[a]]), memo=Array(1<<N).fill(-1);memo[0]=0;
 function mw(S){if(memo[S]>=0)return memo[S];let bit=S&-S,i=31-Math.clz32(bit),R=S^bit;return memo[S]=Math.max(mw(R),w[i]+mw(R&~adj[i]));}
 const twiceBound=E*L-2*mw((1<<N)-1);worst=Math.max(worst,twiceBound);
 if(twiceBound>=16*L)throw Error("insertion bound");
}
function assign(j,co,Eout){
 if(co+2*(6-j)<19-Eout)return;
 if(j===6){evaluate(5+co+Eout);return}
 for(let a of patterns){
  const c=pc[a];if(co+c+2*(5-j)<19-Eout)continue;
  let valid=true;for(let i=0;i<j;i++)if((adj[5+j]>>(5+i)&1)&&(a&pa[i])){valid=false;break}
  if(!valid)continue;pa[j]=a;
  for(let i=0;i<5;i++)if(a>>i&1)edge(i,5+j);
  assign(j+1,co+c,Eout);
  for(let i=0;i<5;i++)if(a>>i&1){adj[5+j]^=1<<i;adj[i]^=1<<(5+j)}
 }
}
for(let b=0;b<1<<15;b++){
 const k=pc[b];if(k<7||k>9)continue;let ok=true;
 for(let t=0;t<15;t++)if(b>>t&1){let [i,j]=pairs[t];if(adj[5+i]&adj[5+j]){ok=false;break}edge(5+i,5+j)}
 if(ok){outer++;assign(0,0,k)}
 for(let i=5;i<11;i++)adj[i]=0;
}
if(outer!==775||count!==185350||worst!==26320)throw Error(JSON.stringify({outer,count,worst}));
console.log({outer,count,worst});
```

Integrality yields FAS<=7 for every such graph. The ten-event extremizer plus an isolated event, or the 5×6 witness above, attains 7. Therefore the exact extra legal reversal cost is 14 at eleven, without bipartite restriction.

## Archive splices
- [Petersen uniform crossing portfolios](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-uniform-crossing-covers-fifteen-independent-switches.md): a fixed marked pair partitions an orbit into independent checkerboards. Here fixing a C5 gives a finite contact alphabet and independent-set credits, not a census over orientations.
- [8–9 square-sum / Zeckendorf Ferrers fork](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md): retain the cheap cyclic boundary chart, then mark only the exceptional live seam. Our affine bound handles the sparse part and exact contact charts handle the remaining dense part.
- [Eleven Steiner omission banks on 31 tournament labels](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-31-eleven-cyclic-steiner-omission-banks.md): exact coverage of marked pair-distance classes is a separate question from switching distance; our contact enumeration certifies a switching tariff via independent insertion, never equating those resources.
