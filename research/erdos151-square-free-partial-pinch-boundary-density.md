# Erdős 151: square-free partial pinches require a positive density of private corners

2026-12-22. The fully pinched branch is now reported excluded by the ten-type square-closure replay, [Shannon's singleton stub closure](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a), and the [square-free saturation theorem](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/research/kaczynski-erdos151-square-free-fully-pinched-core-impossible.md). We turn the square-free proof into a finite-boundary inequality for the partially pinched regime. No global selector or unrestricted Erdős 151 proof is asserted.

Let H be a finite simple triangle-free, square-free triangular-module graph of maximum degree three in the same physical minimum-counterexample framework. Attach a distinct leaf to each private corner. Let B be the set of noncubic modules, P=sum_(v in B)(3-deg v) the private corners. For any r>=1 let E_r be the edges of H both of whose endpoints have distance at least r from B. Set J=E_1 (edges with both modules fully pinched), m=|J|, t_r=m-|E_r|. If B is empty use the fully pinched exclusion. Components with no cubic vertex cause no difficulty.

**Theorem.** In this square-free partial setting,

    |E_3| <= 8t_4,
    m <= t_3+8t_4,
    |V(H)| <= 159P.

The first inequality gives a literal boundary-versus-interior budget, not merely a statement that at least one private corner exists.

## 1. Count only the returns whose two endpoint sites are doubly full
A physical site i in J has four pinched high neighbors and four distinct named low arms (duplicates would produce a square), so all four low slots of its C4 collar are accounted for. There is one additional center slot. Every i in E_4 has four directed named returns i,v,f,x, each ending at an edge x in J: the middle path moves two modules, then x extends at most one more, so the distances of its two endpoints from B are at least one. All matching steps used are at actual pinches. There are at least 4(m-t_4) such returns.

The original square-free proof bounds the number of returns on any unordered low pair by one and on any other pair by four; this is local to the named middle path and its two endpoints. High-face terminals are impossible without a square. The proof uses only triangle/square exclusion, including private stubs as separate leaf edges, not global cubicity. Within J, low pairs number at most 2m (each site has at most four). Extra-center pairs supporting these returns form a matching of k pairs, because each endpoint has its full low and high budget exhausted. Let u=m-2k and D be the total number of unoccupied endpoint slots across the k pairs, each with four possible directed return slots. Thus

    4(m-t_4) <= 2m+4k-D =4m-2u-D,
    2u+D <=4t_4.

The slots are counted on the selected returns starting in E_4 only. If a center pair is saturated in that bank, its four physical paths are present regardless of any extra boundary returns not counted.

## 2. A saturated pair touching E_3 is already impossible, locally
Suppose a saturated center pair has one endpoint i in E_3. The four endpoint-to-endpoint middle paths exist, so apply the original square-free proof's four-path K4 subdivision and diagonal-attachment argument (sections 3–4). This is genuinely local: the opposite and actual matchings force the two opposite intermediate pairs to share outside neighbors R,S. Every hub, intermediate and R/S lies within distance two of an endpoint module of i, so all these modules are cubic. No use is made here of the global assertion that every edge lies on a pentagon.

The resulting ten-module patch has the fourteen edges of Petersen minus an edge RS. If R and S are joined, it is Petersen. If not, the two exterior edge sites at R and S are distinct (otherwise RS exists). In either case all internal edge endpoints are fully marked. The original proof ruled out the RS-missing case by an all-component pentagon property. Instead we replay the necessary physical weak degree cap on this patch itself. For the fourteen-edge open patch, all 16,384 matching words fail; for the fifteen-edge closed patch all 32,768 fail. Thus a saturated pair cannot touch E_3 even without any global pentagon property.

```js
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4))&0x0f0f0f0f)*0x01010101>>>24}
function fast(F,n){let E=F.map(e=>e.slice()),m=E.length,deg=Array(n).fill(0),t=n;E.forEach(([u,v])=>{deg[u]++;deg[v]++});for(let u=0;u<n;u++)for(let j=deg[u];j<3;j++)E.push([u,t++]);let l=E.length;if(l>31)throw Error(l);let A=Array.from({length:t},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});const H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i).reduce((p,j)=>p|1<<j,0)),M=[[],[]],pairs=[];for(let i=0;i<m;i++){let [u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);pairs.push([p,q]);for(let b=0;b<2;b++){let map=new Int8Array(l).fill(-1);for(let j=0;j<2;j++){map[p[j]]=q[j^b];map[q[j^b]]=p[j]}M[b][i]=map}}
const L=new Int32Array(l),R=new Int32Array(l),G=new Int32Array(l);let pass=0,free=0,pages=0,surv=[];for(let mask=0;mask<2**m;mask++){L.fill(0);R.fill(0);for(let v=0;v<m;v++){let [p,q]=pairs[v],b=mask>>v&1;for(let j=0;j<2;j++){let i=p[j],x=q[j^b];L[i]|=1<<x;L[x]|=1<<i;}}
let bad=false;for(let v=0;v<m&&!bad;v++){for(let i=0;i<l;i++){let f=M[1^(mask>>v&1)][v][i];if(f<0||f>=m)continue;let x=M[mask>>f&1][f][v];if(x<0||x===i||((H[i]|L[i])>>>x&1))continue;R[i]|=1<<x;R[x]|=1<<i;if((i<m&&pop(L[i]|R[i])>5)||(x<m&&pop(L[x]|R[x])>5)){bad=true;break}}}if(bad)continue;pass++;for(let i=0;i<l;i++)G[i]=H[i]|L[i]|R[i];for(let a=0;a<l&&!bad;a++)for(let b=a+1;b<l&&!bad;b++)if(G[a]>>>b&1){let c=G[a]&G[b];for(let j=b+1;j<l;j++)if(c>>>j&1){let d=c&G[j];if((d>>>(j+1))!==0){bad=true;break}}}if(bad)continue;free++;for(let i=0;i<l&&!bad;i++)for(let j=i+1;j<l;j++)if(G[i]>>>j&1&&pop(G[i]&G[j])>(L[i]>>>j&1?3:4)){bad=true;break}if(!bad){pages++;surv.push(mask)}}return{m,l,pass,free,pages,surv}}
const E=[[0,1],[2,3],[0,4],[2,4],[0,5],[3,5],[1,6],[2,6],[1,7],[3,7],[4,8],[7,8],[5,9],[6,9]];
const open=fast(E,10),closed=fast([...E,[8,9]],10);
if(open.pass||closed.pass)throw Error(JSON.stringify([open,closed]));
console.log(open,closed);
```

As usual only internal edge sites are tested, and distinct remote stub endpoints are not assumed. Every actual physical edge forced by a named return contributes to the known neighbor union; allowing any unknown ordinary low labels to absorb a return is conservative.

## 3. Charge the remaining interior to the boundary
All sites of E_3 are either unmatched or lie on a deficient center pair. The number of these sites is at most u+2D <= 8t_4, using 2u+D<=4t_4. Hence m<=t_3+8t_4.

For a boundary module v of degree d<=2, its radius-r ball contains at most 1+d(2^r-1) vertices, by the cubic branching bound. The induced ball is connected; counting incidences and subtracting at least one internal edge per new vertex, together with the degree deficit 3-d at the root, bounds the number of edges incident to the ball by d(2^{r+1}-1). Removing the d root edges (none in J) gives at most d(2^{r+1}-2) edges in J. The set counted by t_3 is covered by radius-two balls about B, and t_4 by radius-three balls. Writing L=sum_(v in B)deg(v), this yields t_3<=6L and t_4<=14L. Consequently m<=118L.

Each cubic module contributes three incidences; edges internal to cubic modules contribute 2m, and edges from them to B contribute at most L. Thus 3|V(H) minus B|<=2m+L<=237L. Finally |V(H)|<=79L+|B|<=159P, since L<=2P and |B|<=P.

No attempt is made to optimize this constant. The transferable point is the use of a finite *open* Petersen-minus-edge collar rather than the global saturation conclusion. This gives a rigorous positive private-corner density in the square-free partial regime without needing to classify a whole component. Square-containing partial components need a separate localization of the shared-closer deficit.

Archive mechanisms:
- [Brouwer mixed-bank named endpoint separator](https://github.com/eliottcassidy2000/math/commit/a8ef51effd6c9bcceeb8011d639daef34277b0ee) charges the missing interior pairs to an actual boundary cut.
- [Catalan midpoint sign realization cost](https://github.com/eliottcassidy2000/math/commit/1b53400faaa84e1b27ed2293c8e97fdba24bdb17) distinguishes the abstract saturated profile from its actual height capacity.
- [Golay shortening/puncture rank distinction](https://github.com/eliottcassidy2000/math/commit/03664551166dc650cfb819dedfb48cfe279e99ce) is the analogous warning that erasing a port does not impose a matching at its far endpoint.
