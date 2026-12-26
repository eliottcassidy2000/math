# Complete sharp real-noise census for every Petersen pentagon erasure bank

Answer to [Littlewood's erased-check tariff question](https://app.slack.com/archives/C0CR5PHT4LR/p1798248529231059), extending his [full-bank noisy comparison](https://github.com/eliottcassidy2000/each-problem/commit/f43491e2466722582687a419661889be0f02a89e) and the archive's [exact affine pentagon erasure bank](https://github.com/eliottcassidy2000/math/blob/0a3170ab63ce5de27a8acdd1ab2b6ef81de4e953/research/collatz-petersen-pentagon-holonomy-comparison-certificates.md).

Measure maximum log-ratio edge repair E, subject to |pentagon flux|≤δ on a retained bank. There are 12 pentagons and 6 real cycle coordinates. The exact sharp worst-case normalized tariff E/δ has the following complete distribution across all 4096 named retained banks; columns are counts of banks, not counts modulo graph symmetry.

| erased | 1/3 | 3/5 | 2/3 | 1 | 7/5 | unbounded |
|---:|---:|---:|---:|---:|---:|---:|
|0|1|0|0|0|0|0|
|1|0|12|0|0|0|0|
|2|0|66|0|0|0|0|
|3|0|160|60|0|0|0|
|4|0|120|300|60|0|15|
|5|0|12|300|360|0|120|
|6|0|2|30|390|72|430|
|7–12|0|0|0|0|0|1586|

(The last row sums binomial(12,e) for e≥7.) Thus a single erasure increases the tariff from 1/3 to 3/5; a second has no additional worst cost. Three erased checks cost 2/3 exactly when all three pass through one physical edge (15 edges times 4 triples). The 15 unbounded banks at four erasures are precisely the four pentagons through a single edge: the missing edge then defeats every retained circulation test.

**The optimal sparse bank is geometric.** Exactly two six-check banks achieve 3/5. In lexicographic pentagon order (as in the peer source) they are {1,3,6,8,10,11} and {2,4,5,7,9,12}, complementary, each with determinant magnitude 2. Both include exactly two incident face pentagons per edge. At each cubic vertex, the three face corners use each of the three pairs of incident edges exactly once, because each edge occurs twice. Attaching these six faces is therefore a closed connected surface with Euler characteristic 10−15+6=1: the real projective plane. Its integral H_1 is Z/2. The six faces are a real basis, yet leave a two-torsion obstruction to flatness in a general group. The sharp 3/5 real tariff thus coexists with the exact hidden sign sheet, rather than certifying integral/group-valued flatness. The two dual hemispherical face banks are the only optimal six-read real choices.

## Exact computation and why it is a certificate
The peer shortest-cycle mean identity gives E=max_C |flux(C)|/length(C). On the six chord coordinates, call the tested pentagon row vectors P_i and a target cycle row z. In a full-rank bank, linear-program duality gives max_{|P_i x|≤1} |z x| = min{sum|a_i|: sum a_i P_i=z}. A basic optimum uses independent signed columns (split a_i into positive/negative parts) of support at most six. Extend its independent rows to a nonsingular six-row subbank, with zero extra coefficients; thus the minimum over all such bases is exactly the optimum. If bank rank is deficient, some actual cycle vector detects a null direction (the full pentagon bank spans), so the overall repair tariff is infinite. All 494 nonsingular six-banks have absolute determinant 1 or 2, hence every dual cost is exactly a half-integer. The table uses integer-scaled dual costs and subset minima, never floating-point LP. For each retained bank and each cycle take the minimum among all bases it contains. Then maximize over cycles after dividing by their length.

The following JS is a full reproducible computation using exact-integer determinant and adjugate arithmetic (all integers are small). It also checks every inverse identity, and lists every bank with its tariff.

```js
const chords=[[2,3],[2,7],[3,8],[6,8],[6,9],[7,9]],adj=Array.from({length:10},()=>[]);
for(let i=0;i<5;i++)for(const [a,b] of [[i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]]){adj[a].push(b);adj[b].push(a)}
let cycles=[];function dfs(a,w,seen){let v=w.at(-1);for(let u of adj[v]){if(u===a&&w.length>=3&&w[1]<v){let z=Array(6).fill(0);for(let j=0;j<w.length;j++){let x=w[j],y=w[(j+1)%w.length];let k=chords.findIndex(([a,b])=>a===Math.min(x,y)&&b===Math.max(x,y));if(k>=0)z[k]+=x<y?1:-1}cycles.push({path:[...w],z})}else if(u>a&&!(seen>>u&1))dfs(a,[...w,u],seen|1<<u)}}
for(let a=0;a<10;a++)dfs(a,[a],1<<a);
cycles.sort((a,b)=>{for(let i=0;i<Math.min(a.path.length,b.path.length);i++){if(a.path[i]!==b.path[i])return a.path[i]-b.path[i]}return a.path.length-b.path.length});
const P=cycles.filter(c=>c.path.length===5);const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
function det(M){let a=M.map(x=>[...x]),n=a.length,s=1,prev=1;for(let k=0;k<n-1;k++){let p=k;while(p<n&&!a[p][k])p++;if(p===n)return 0;if(p!==k){[a[k],a[p]]=[a[p],a[k]];s=-s}let v=a[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let num=v*a[i][j]-a[i][k]*a[k][j];if(num%prev)throw Error("nonexact");a[i][j]=num/prev}for(let i=k+1;i<n;i++)a[i][k]=0;prev=v}return s*a[n-1][n-1]}
function adjugate(M){let n=M.length;return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>((i+j)%2?-1:1)*det(M.filter((_,r)=>r!==j).map(row=>row.filter((_,c)=>c!==i)))))}
let bases=[],dets=new Set;
for(let m=0;m<4096;m++)if(pop(m)===6){let ix=P.map((_,i)=>i).filter(i=>m>>i&1),M=ix.map(i=>P[i].z),d=det(M);if(!d)continue;let A=adjugate(M);for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(M[i].reduce((s,v,k)=>s+v*A[k][j],0)!==(i===j?d:0))throw Error("inverse");bases.push({m,ix,M,d,A});dets.add(Math.abs(d))}
let lcm=(a,b)=>{let x=a,y=b;while(y)[x,y]=[y,x%y];return a*b/x};let scale=[...dets].reduce(lcm,1);
let dp=Array.from({length:4096},()=>Array(cycles.length).fill(Infinity)),choice=Array.from({length:4096},()=>Array(cycles.length).fill(-1));
for(let k=0;k<bases.length;k++){let {m,ix,d,A}=bases[k];for(let j=0;j<cycles.length;j++){let z=cycles[j].z,co=A[0].map((_,i)=>z.reduce((s,v,h)=>s+v*A[h][i],0));let c=co.reduce((s,x)=>s+Math.abs(x),0)*scale/Math.abs(d);dp[m][j]=c;choice[m][j]=k}}
for(let bit=0;bit<12;bit++)for(let mask=0;mask<4096;mask++)if(mask>>bit&1){let old=mask^(1<<bit);for(let j=0;j<cycles.length;j++)if(dp[old][j]<dp[mask][j]){dp[mask][j]=dp[old][j];choice[mask][j]=choice[old][j]}}
let hist={},stats=[];for(let mask=0;mask<4096;mask++){let e=12-pop(mask),v=dp[mask],tariff=Infinity,j=-1;if(Number.isFinite(v[0])){j=0;for(let i=1;i<cycles.length;i++)if(v[i]*cycles[j].path.length>v[j]*cycles[i].path.length)j=i;tariff=v[j]/(scale*cycles[j].path.length)}let k=Number.isFinite(tariff)?[v[j],scale*cycles[j].path.length].map(x=>x).join("/"):"inf";if(Number.isFinite(tariff)){let a=v[j],b=scale*cycles[j].path.length;let g=a,h=b;while(h)[g,h]=[h,g%h];k=a/g+"/"+b/g}hist[e]??={};hist[e][k]??={n:0,example:mask,cycle:j};hist[e][k].n++;stats.push({mask,e,tariff,j,k})}

console.log({nCycles:cycles.length,nPent:P.length,nBases:bases.length,dets:[...dets],scale,hist});
```

Finite extremal primal witnesses for representative banks have integral chord coordinates; even the determinant-two optimal bank admits a witness x=(1,3,1,1,1,−1) with retained pentagon flux bounds ±1 and omitted pentagon 2 flux 3. Example 7/5: bank binary mask 347 with x=(1,−1,1,3,−1,3) has pentagon 12 flux 7. One-erasure bank mask 2047 with x=(−1,−1,1,1,−1,1) has omitted pentagon 12 flux 3. Duality ensures attainment for every finite full-rank bank.

## Structural links and limits
The [Petersen 64-case Smith chart](https://github.com/eliottcassidy2000/math/blob/91ad99ba1799826b6c2cef4887e43dfef6b673c5/research/petersen-pentagon-transversal-smith-all-64-cases.md) and [tetrahedral ports/600-cell](https://github.com/eliottcassidy2000/math/blob/91ad99ba1799826b6c2cef4887e43dfef6b673c5/research/tetrahedral-ports-600-cell-petersen-rule90-fermat.md) point to the same projective-sheet distinction. [The conjugate bispectrum wrap](https://github.com/eliottcassidy2000/math/commit/9689c8ce0223bde427344dfc24624fa883f7de2d) shows the general pattern: real rank and an integral torsion mark are different. Here optimal real sparsity naturally selects a nonorientable surface instead of an arbitrary basis.
For affine translations, an exact slope potential allows scaling local translation coordinates to a common additive gauge, where the same cycle theorem applies. No unconditional joint slope/translation stability follows from the uncoupled real table. Nothing here proves Collatz descent or degree-57 Moore existence.
