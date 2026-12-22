# Erdős #151, degree nine: bipartite four-page seams reduce to six-star theta locks

**Exact conditional reduction, not the full degree-nine theorem.** Work in a hypothetical vertex-minimum K4-free non-extendible host with maximum degree nine and book cap four (after the established five-page peel). In this note assume additionally that at EVERY four-page edge uv, both endpoint links with the other endpoint deleted are bipartite. This is a restricted branch of the current nine-site atlas; the general nonbipartite branch is not addressed.

## 1. Bipartite-root four-port atlas

Start with the [nine-site frozen link atlas](shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md). Generate all 1,897 triangle-free unlabelled nine-site graphs (padding allowed); retain the 75 hostile graphs with maximum link degree <=4. Root each at a degree-four site (121 named roots, before taking rooted isomorphisms). Exactly 58 of these roots have a bipartite reduced link. Each root exposes four distinct common-neighbor ports. For every signing of the reduced link, retain the exact set of four-bit words attainable by a legal star coloring.

With port permutations there are 778 distinct banks from the bipartite roots. Two banks X,Y glue iff some x in X, y in Y have disjoint one-sets or have union all four ports. Of all 605,284 ordered pairs, precisely SIX fail: they are the ordered distinct pairs of the three banks consisting of complementary two-subsets, namely {3,12}, {5,10}, {6,9} in bitmask notation. Thus both endpoints must expose exactly their two bipartition words, with the two partitions crossing.

There are only five named-root occurrences generating those banks, over four unlabelled full links. In all four types the four ports split into twins {0,1} and {2,3}; each twin pair joins its own two private vertices. The reduced link has these eight port-private edges plus respectively a two-edge star, a two-edge matching, a three-edge path, or the complete K2,2 between the two private groups. Under an appropriate relabeling these are the rooted types with E given in the replay. In particular all four ports have link degree three before deletion. Each bad signing forces opposite frozen colors on the two edges at each port: if they were equal, choose the bipartition phase permitting the port flip. The full pair census also verifies any one movable port-private edge on either side breaks the incompatible pair, with the other frozen side fixed.

Under the **all-four-page-root-bipartite hypothesis**, the last two rooted types cannot occur at all: their full links have other degree-four roots whose reduced links are nonbipartite. The first type has two degree-four roots, both of the listed star type. The second has just one degree-four root. Hence the four-page graph in this branch consists of paths and cycles; both endpoints of any residual four-page edge are nine-degree vertices of one of these two types.

## 2. A third removal forces a named matching collar

Remove u,v and one common port w. Its link in the remaining graph has two specified private pairs R and S from the two endpoint charts; the pairs are nonadjacent internally, and the other at most three sites are unconstrained. To retain a failed u,v seam, EVERY extension of w's outside star must give OPPOSITE colors on each of R and S: any equality repairs the original pair as above.

Enumerate triangle-free seven-site graphs of max degree <=4, root two disjoint nonadjacent pairs of degree <=3, add u,v with uv an edge and their two pair contacts, and require the resulting nine-site link hostile. In the all-bipartite-root branch accept full links only of max degree <=3 or the two surviving exceptional full link types. The exact test leaves 65 named pair charts, 9,504 frozen signings. Only 24 signings in SIX charts force both private pairs unequal. In every one of the six charts:
- the full link of w actually has max degree THREE, so w lies off the four-page backbone;
- the physical cross-edges between the two private pairs are exactly a matching of size two;
- the projected four-bit bank on the private pairs is either two complementary phase words or a singleton. Twenty signings have two words and four have one.

In the singleton case there is just one named seven-site chart: a theta with branch vertices 5,6 and paths 5-0-3-6, 5-1-4-6, 5-2-6, lengths 3,3,2. Its prescribed pairs are {0,4} and {1,3}. The four frozen sign masks in the displayed edge order are 86,102,153,169. Flipping either edge of the short path restores both phases; flipping any other edge permits an equality at one of the two port pairs. This is a local condition: those frozen edges are not presumed freely recolorable in G minus the removed vertices.

If every common port defeats this third-star test, the two private groups R0,R1 of u and S0,S1 of v have a literal matching between every Ri,Sj, because the two port partitions cross. In total this is a 2-regular bipartite cross graph on eight private sites, either one C8 or two C4s. These are structural necessary conditions, not inferred just by matching counts.

## 3. Six-star repair: at least two genuinely pinned theta ports are necessary

Delete u,v AND all four common ports. The four common ports are independent by K4-freeness, so independently extend their outside stars. Each of their links has at most seven sites and is universally extensible (the frozen-link atlas). Any feasible assignment permitting either private pair to be equal repairs u,v immediately. Otherwise use the hard banks of Section 2: each is a singleton or a complementary pair on the two named orientation bits, with some relative alignment. In the most permissive model allow all six possible such banks at each port (four singletons and the two complementary doubletons), independently of each other and the other exterior edge signs.

Normalize the shared port chart as a 2x2 grid with u grouping rows and v grouping columns. At both reduced stars the eight port-private signing bits are then fixed by the four chosen port states. There are two inter-private edge sign bits on each side. For the two surviving endpoint types (star or matching), enumerate their two internal signs, four banks and the actual crossing row/column alignment. For each state choice, reinsert u,v exactly using the four-bit bank compiler; failure for all state choices is equivalent to both stars having the exceptional bank {3,12} in their local coordinates.

Of 82,944 trials, 1,444 fail the deliberately overpermissive joint test:
| u,v types | 2 forced ports | 3 forced ports | 4 forced ports |
|---|---:|---:|---:|
| star,star | 0 | 32 | 144 |
| star,matching | 0 | 96 | 216 |
| matching,star | 0 | 96 | 216 |
| matching,matching | 32 | 288 | 324 |

No failure has zero or one forced port. If either endpoint is the star type, at least THREE ports must be genuinely forced. Thus an all-bipartite-root four-page residual cannot survive at all unless at least two (often three) of its four common ports carry the exact singleton theta collar. The only removed-removed edges are the original uv and its four incident triangles, and the remaining edges from removed vertices to their neighbors are exactly the frozen-star constraints already enforced, so this is a valid simultaneous six-vertex induction step whenever the test passes.

The unresolved case is to couple the forced degree-two spokes of those theta collars or show their underlying incidence geometry cannot jointly persist; the 1,444 overpermissive failures are not necessarily realizable by a global host. We do not assert a contradiction for all bipartite roots, much less for the general degree-nine atlas.

## Older sources, peer connection

- [Exact locked components in apex triangle moves](apex_triangle_exact_distance_locked_components.md): moving a shared auxiliary object can release two otherwise locked local states; here deleting all four ports exposes exactly their independent external phases.
- [Five-vertex Gaussian phase squares](tournament-five-gaussian-phase-squares.md): the row/column crossing coordinates are literal marked bits, not unlabeled phase totals.
- [Square-sum Ferrers one-bit port lift](../05-knowledge/results/squaresum_ferrers_three_bit_port_lift_20261209/README.md): actual fold endpoints preserve the release bit in a fixed port chart.

The result refines [the full four-page paired-star atlas](hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md) and the recent all-page cross-Sperner entropy / mobile-bank tests. Instead of assuming a larger bank, it asks whether a third or six-vertex deletion actually generates a second phase. The added restriction on bipartite roots is substantive and explicitly retained.

## Replay
The three blocks below are standalone and reproduce the pair, third-star, and six-star checks respectively. Padding by isolated sites is permitted throughout. In the second scan the exceptional full-link keys are generated from the two literal nine-site adjacency arrays obtained in the first. The first scan uses the earlier atlas's exact canonicalization and edge-bipartization filter.

### Pair scan
```js

function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}
function badsign(A){let E=edges(A),l=1<<E.length,covered=new Uint8Array(l),remaining=l;
 for(let b=0;b<(1<<A.length);b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){if(!covered[fixed|s]){covered[fixed|s]=1;remaining--}if(!s)break}if(!remaining)break}
 return {remaining,covered}}

let L=[[]];for(let n=0;n<9;n++){let M=new Map;for(let A of L)for(let s=0;s<1<<n;s++){if(A.some((a,i)=>(s>>i&1)&&(a&s)))continue;let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s),key=canon(B);if(!M.has(key))M.set(key,B)}L=[...M.values()]}
const H=L.filter(A=>cutdef(A)>1&&Math.max(...A.map(pop))<=4);
function profile(A,u){
 let ports=A.map((_,i)=>i).filter(i=>A[u]>>i&1),others=A.map((_,i)=>i).filter(i=>i!==u&&!ports.includes(i)),P=ports.concat(others),E=[];
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(A[P[i]]>>P[j]&1)E.push([i,j]);
 let S=new Uint16Array(1<<E.length);
 for(let b=0;b<256;b++){
 let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});
 for(let s=free;;s=(s-1)&free){S[fixed|s]|=1<<(b&15);if(!s)break}
 }
 const M=new Map();for(let s=0;s<S.length;s++)if(!M.has(S[s]))M.set(S[s],s);
 return {E,M,ports,P};
}
let rooted=[];for(let i=0;i<H.length;i++)for(let u=0;u<9;u++)if(pop(H[i][u])===4)rooted.push({i,u,...profile(H[i],u)});
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]))}
const Ps=perm([0,1,2,3]);
function permute(S,p){let T=0;for(let b=0;b<16;b++)if(S>>b&1){let q=0;for(let i=0;i<4;i++)if(b>>i&1)q|=1<<p[i];T|=1<<q;}return T}
function bip(E){let A=Array.from({length:8},()=>[]);for(let[a,b]of E){A[a].push(b);A[b].push(a)}let c=Array(8).fill(-1);for(let i=0;i<8;i++)if(c[i]<0){c[i]=0;let Q=[i];for(let j=0;j<Q.length;j++)for(let v of A[Q[j]]){if(c[v]<0){c[v]=1-c[Q[j]];Q.push(v)}else if(c[v]===c[Q[j]])return false}}return true} const all=new Map();
for(let k=0;k<rooted.length;k++)if(bip(rooted[k].E))for(let [m,s] of rooted[k].M)for(let p=0;p<24;p++){let q=permute(m,Ps[p]);if(!all.has(q))all.set(q,{k,m,s,p})}
function badmask(P){let Q=0;for(let q=0;q<16;q++){let ok=true;for(let p=0;p<16;p++)if(P>>p&1&&(!(p&q)||(p|q)===15)){ok=false;break}if(ok)Q|=1<<q}return Q}
let failures=[],pairs=0,badprofiles=0,minSize=16;
for(let [P,x] of all){if(!P)continue;let B=badmask(P);if(B)badprofiles++;minSize=Math.min(minSize,pop(P));for(let [Q,y] of all){if(!Q)continue;pairs++;if((Q&B)===Q)failures.push({P,Q,x,y})}}
if(H.length!==75||rooted.length!==121||all.size!==778||failures.length!==6)throw Error("pair scan");
const badSet=new Set(failures.flatMap(z=>[z.P,z.Q]));let badRoots=[];
for(let k=0;k<rooted.length;k++)if(bip(rooted[k].E)){let hits=[...rooted[k].M].filter(([m])=>Ps.some(p=>badSet.has(permute(m,p))));if(hits.length)badRoots.push({k,i:rooted[k].i,u:rooted[k].u,E:rooted[k].E,hits})}
console.log({graphs:H.length,rooted:rooted.length,bip:rooted.filter(x=>bip(x.E)).length,profileTypes:all.size,pairs,failures,badRoots});
if(badRoots.length!==5||badRoots.some(r=>r.hits.length!==1||r.hits[0][0]!==4104))throw Error("exception roots");
```

### Third-star scan
```js

function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}
function badsign(A){let E=edges(A),l=1<<E.length,covered=new Uint8Array(l),remaining=l;
 for(let b=0;b<(1<<A.length);b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){if(!covered[fixed|s]){covered[fixed|s]=1;remaining--}if(!s)break}if(!remaining)break}
 return {remaining,covered}}

const KEY68=canon([176,176,448,448,259,259,12,15,60]),KEY69=canon([112,176,448,448,259,259,13,14,60]);
let L=[[]];for(let n=0;n<7;n++){let M=new Map;for(let A of L)for(let s=0;s<1<<n;s++){if(A.some((a,i)=>(s>>i&1)&&(a&s)))continue;let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s),key=canon(B);if(!M.has(key))M.set(key,B)}L=[...M.values()]}
let graphs=0,charts=0,signTrials=0,fail=0,failCharts=0,examples=[],bankHist={},forced=[];
for(let A of L){if(Math.max(...A.map(pop))>4)continue;graphs++;let E=edges(A),N=1<<E.length,assign=Array.from({length:N},()=>[]);
for(let b=0;b<128;b++){let f=0,g=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)g|=1<<k;else if(!x)f|=1<<k});for(let s=g;;s=(s-1)&g){assign[f|s].push(b);if(!s)break}}
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)if(!(A[a]>>b&1)&&pop(A[a])<=3&&pop(A[b])<=3)for(let c=a+1;c<7;c++)if(c!==b)for(let d=c+1;d<7;d++)if(d!==b&&!(A[c]>>d&1)&&pop(A[c])<=3&&pop(A[d])<=3){
 // nodes of L'_w labeled as the two private port-pairs; all other nodes are extra.
 // no additional constraints; disjoint nonedges.
 let B=A.map((s,i)=>s|((i===a||i===b)?128:0)|((i===c||i===d)?256:0)).concat((1<<a)|(1<<b)|256,(1<<c)|(1<<d)|128);if(cutdef(B)<=1)continue;let dc=Math.max(...B.map(pop));if(dc===4&&![KEY68,KEY69].includes(canon(B)))continue;let bad=0,sign=-1;charts++;
 for(let s=0;s<N;s++){signTrials++;if(assign[s].every(q=>((q>>a^q>>b)&1)&&((q>>c^q>>d)&1))){bad++;sign=s}}
 if(bad){for(let s=0;s<N;s++)if(assign[s].every(q=>((q>>a^q>>b)&1)&&((q>>c^q>>d)&1))){let m=[...new Set(assign[s].map(q=>((q>>a&1)|((q>>b&1)<<1)|((q>>c&1)<<2)|((q>>d&1)<<3))))].sort((i,j)=>i-j);let k=m.join(",");bankHist[k]=(bankHist[k]??0)+1;if(m.length===1)forced.push({A,E,pairs:[[a,b],[c,d]],s,m});if(B.some(x=>pop(x)>3))throw Error("not cubic");let nc=0;for(let i of [a,b])for(let j of [c,d])if(A[i]>>j&1)nc++;if(nc!==2||[a,b].some(i=>pop(A[i]&((1<<c)|(1<<d)))!==1)||[c,d].some(i=>pop(A[i]&((1<<a)|(1<<b)))!==1))throw Error("not matching");}fail+=bad;failCharts++;if(examples.length<5)examples.push({A,E,pairs:[[a,b],[c,d]],bad,sign,words:assign[sign]})}
}
}
if(charts!==65||signTrials!==9504||fail!==24||failCharts!==6||forced.length!==4)throw Error("three-star census");console.log({graphs,charts,signTrials,fail,failCharts,bankHist,forced});
```

### Six-star scan
```js
function profiles(E){let S=new Uint16Array(1<<E.length);for(let b=0;b<256;b++){let fixed=0,free=0;E.forEach(([i,j],k)=>{let x=b>>i&1,y=b>>j&1;if(x!==y)free|=1<<k;else if(!x)fixed|=1<<k});for(let s=free;;s=(s-1)&free){S[fixed|s]|=1<<(b&15);if(!s)break}}return S}
const common=[[0,4],[0,5],[1,4],[1,5],[2,6],[2,7],[3,6],[3,7]];
const S=[profiles(common.concat([[4,7],[5,7]])),profiles(common.concat([[4,6],[5,7]]))];
const banks=[[0],[1],[2],[3],[0,3],[1,2]],perm=[0,2,1,3];let hist={},examples={},tests=0,bad=0;
for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let h=0;h<4;h++)for(let g=0;g<4;g++)for(let z=0;z<1296;z++){let R=[],a=z;for(let t=0;t<4;t++){R.push(banks[a%6]);a=a/6|0}let nfix=R.filter(x=>x.length===1).length;
function rec(k,bu,bv){if(k===4)return S[i][bu|h<<8]===4104&&S[j][bv|g<<8]===4104;
return R[k].every(m=>rec(k+1,bu|((m&1)?2:1)<<(2*k),bv|((m>>1)?2:1)<<(2*perm[k])))}
tests++;if(rec(0,0,0)){bad++;let key=i+","+j+","+nfix;hist[key]=(hist[key]??0)+1;if(!examples[key])examples[key]={i,j,h,g,R};if(nfix<2||nfix<3&&(i===0||j===0))throw Error("unexpected");}}
if(tests!==82944||bad!==1444)throw Error("six-star census");
console.log({tests,bad,hist,examples});
```
