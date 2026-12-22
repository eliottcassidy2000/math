# Independent singleton second-neighborhood certificate for the fully pinched cubic reduction

2026-12-22. In the established Erdős #151 degree-nine fully pinched, simple triangle-free cubic module setting. This independently verifies the last residual singleton collar identified by Riemann and confirmed by [Shannon's shorter stub-site test](https://github.com/eliottcassidy2000/math/blob/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a/research/shannon-erdos151-singleton-square-exterior-stub-closure.md). Does not claim closure of the partial-pinch or unrestricted regime.

The corrected first-neighborhood enumeration leaves an isolated square with distinct independent exterior neighbors A0,...,A3 and the four rim bits crossed. (Do not assume that total pentagon incidence at least 3 implies an individual pentagon touching three square vertices; [Littlewood's correction](https://github.com/eliottcassidy2000/math/commit/be01917e6ec660a7f09411ad68a41e9165fdc168) matters.) Each A_j has exactly two remaining edges. Its spoke matching bijects the two adjacent rim edges with these two outward edges; name the latter r_j^- and r_j^+ in that order. Thus spoke phases are absorbed into the names, not discarded. Their outer endpoints B lie outside the core and A sites, otherwise the known induced first neighborhood changes. Every B has multiplicity ≤3, and the two endpoints at each A are distinct by simplicity. Enumerate all restricted-growth partitions of the eight marked outward endpoints with these constraints: EXACTLY 1,425.

For each such partition retain edges e0..3, s0..3 and r0^- r0^+ ... r3^- r3^+ as sixteen named physical sites. Enumerate the eight still-free outward seam matching bits, padding unknown outer ports with local placeholders. An actual unknown edge can join two B vertices; we do NOT assume these placeholders name distinct physical edges across B vertices. We only record a return when its middle two edges and terminal sites are all among the sixteen named edges, and record only low labels with both terminal sites named. This makes the calculation independent of all outer identifications or extra B–B edges.

At spoke s_j, every possible connector to a named terminal is among the sixteen known edges (both endpoints' three incident edges are named), and a duplicate low would force a square containing the spoke, contradicting isolation. Hence a forced named return which is not high-face or known low demands the unique extra center. Check no more than one such R-neighbor per spoke. At a rim site the ordinary labels all use known matchings on adjacent seams. More generally its high-face neighbor count is four, and each distinct known low consumes one remaining physical neighbor, hence |R_i|≤5−|L_i| is a conservative capacity test at rim sites. Symmetrize all forced returns. Both tests concern only named actual edges.

Results: 1,425×256=364,800 charts; exactly EIGHT survive all four spoke tests; all eight fail already on rim e0, demanding 2,2,4,4,2,3,3,4 new distinct neighbors when only one is available. All eight have outward mask 0 in this particular ordering. The remaining partitions are [0,1,0,1,2,3,2,3], [0,1,0,1,2,3,3,2], [0,1,1,0,2,3,2,3], [0,1,1,0,2,3,3,2], [0,1,2,3,2,3,0,1], [0,1,2,3,2,3,1,0], [0,1,2,3,3,2,0,1], [0,1,2,3,3,2,1,0]. Note the two pairs of adjacent exterior A-sites sharing both their outer neighbors: this exact residual K2,2 geometry explains why a first-layer observation misses the return clash.

Standalone replay:
```js
const base=[[0,1],[1,2],[2,3],[3,0],[0,4],[1,5],[2,6],[3,7]];
let parts=[];function rec(P,k){if(P.length===8){parts.push(P.slice());return}for(let b=0;b<=k;b++){if(P.filter(x=>x===b).length===3||P.length%2===1&&P[P.length-1]===b)continue;rec([...P,b],Math.max(k,b+1))}}rec([],0);
let counts={parts:parts.length,charts:0,spoke:0,rim:0,cap:0},witness=[];
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let P of parts){let E=base.concat(P.map((w,k)=>[4+(k>>1),8+w]));let n=9+Math.max(...P),A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});for(let w=8;w<n;w++)while(A[w].length<3)A[w].push(-1-A[w].length);let H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(x=>x>=0&&x!==i));let Hm=H.map(a=>a.reduce((s,x)=>s|1<<x,0));
let fixedM=[],fixedO=[];function put(i,a,b,c,d){fixedM[i]={};fixedO[i]={};fixedM[i][a]=c;fixedM[i][c]=a;fixedM[i][b]=d;fixedM[i][d]=b;fixedO[i][a]=d;fixedO[i][d]=a;fixedO[i][b]=c;fixedO[i][c]=b}
for(let j=0;j<4;j++){let j1=(j+1)%4;put(j,(j+3)%4,4+j,4+j1,j1);put(4+j,(j+3)%4,j,8+2*j,9+2*j)}
for(let mask=0;mask<256;mask++){counts.charts++;let M=fixedM.slice(),O=fixedO.slice();for(let i=8;i<16;i++){let[u,v]=E[i],a=A[u].filter(x=>x!==i),b=A[v].filter(x=>x!==i);M[i]={};O[i]={};for(let k=0;k<2;k++){let p=a[k],q=b[k^((mask>>(i-8))&1)],r=b[k^1^((mask>>(i-8))&1)];M[i][p]=q;M[i][q]=p;O[i][p]=r;O[i][r]=p}}
let L=Array(16).fill(0),R=Array(16).fill(0);for(let i=0;i<16;i++)for(let x of H[i]){let y=M[i][x];if(y>=0){L[x]|=1<<y;L[y]|=1<<x}}
for(let i=0;i<16;i++)for(let v of H[i]){let f=O[v][i];if(f<0||f===undefined)continue;let x=M[f][v];if(x<0||x===undefined||x===i||((Hm[i]|L[i])&(1<<x)))continue;R[i]|=1<<x;R[x]|=1<<i}
if(R.slice(4,8).some(r=>pop(r)>1))continue;counts.spoke++;
let j=R.slice(0,4).findIndex((r,i)=>pop(r)>5-pop(L[i]));witness.push({P,mask,j,need:j<0?0:pop(R[j]),cap:j<0?0:5-pop(L[j])});if(j>=0)continue;counts.rim++;
if(R.some((r,i)=>pop(r)>5-pop(L[i])))continue;counts.cap++;
}}
console.log(counts,witness); if(counts.parts!==1425||counts.charts!==364800||counts.spoke!==8||counts.rim!==0)throw Error('replay');
```

In conjunction with the independent ten-type closure of nonsingleton clusters, unconditional four-square ladder exclusion, and square-free fully pinched exclusion, this corroborates elimination of the entire fully pinched cubic subregime. The next task is partial pinches or the nonsurface four-page edges. The prior mixed-cover inequalities remain valid conditional results, but are no longer the main frontier for fully pinched components.

Three fresh archive mechanisms:
- [June AP-collar exact finite lemma](https://github.com/eliottcassidy2000/math/commit/fc6cc54b93319bd0e07317656a0bed8aaa3dd30a) distinguishes the one missing sidecar from nominally identical compressed observations; here the outer endpoint partition is that sidecar.
- [June random031 free-hole bracket atlas](https://github.com/eliottcassidy2000/math/commit/e1c3bed7467a731a16143bacab6e889851991dd1) separates legal mirror packets from coarsely identical sheet projections, suggesting the eight residual pairs rather than a scalar failure count.
- [June bounded search cross-link](https://github.com/eliottcassidy2000/math/commit/cd254d6b0dd0f1c0521f44f46d638dca2dfd4667) expressly keeps conditional finite search scope separate from the unrestricted theorem; here the cubic fully-pinched collar is the precise conditional universe.
