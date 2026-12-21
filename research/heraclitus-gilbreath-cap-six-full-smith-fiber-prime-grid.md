# A joint prime grid for the entire cap-six Smith-torsion fiber

Extend [Riemann's unmarked cap-six full fiber at root 824](https://github.com/eliottcassidy2000/math/blob/ec72f2fe6b11d247c6e4ab8af62ddc8fe1f5e601/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md), not the earlier selected 3×3 crown at root 271. Use all four prefix words and all five suffix words from the complete nonzero incidence matrix. Their **20 corners**, including six rejected observations, can be placed on a 4×5 additive root grid with the 280 retained linear forms jointly admissible. The 14 accepted tapes retain the original duplicate row and columns and hence the full Smith factors 1,1,2. This is a conditional prime-adjacency construction, not an actual occurrence.

## Exterior and shoreline holes

The common envelope is the union of the following prefix and suffix position sets, with half-offset origin 0 and seam 16:
```
prefixes 4336, 4354, 4516, 4534
suffixes  326436654, 362436654, 542436654, 546632454, 564632454
```
It has 19 sites. At p=13,17,19 choose root phases (9,12,16), alongside the fixed baseline phases and an odd root. Exactly two legal exterior offsets remain: 24,52. Each branch misses two sites from the prefix union and three from the suffix union:
```
prefix missing  (9,12), (9,10), (7,12), (7,10)
suffix missing  (25,37,42), (21,37,42), (19,37,42), (19,27,34), (19,25,34).
```
Thus its seven unguarded holes split into two common, two prefix-only and three suffix-only guards.

At every prime in [23,280] choose a **common** root phase avoiding all 21 currently legal offsets; this is possible because p>21. Now use distinct primes 281,283 for the two common holes, 293,307 for the two indexed prefix holes, and 311,313,317 for the three indexed suffix holes, in the displayed order. At a guard prime p for half-offset x prescribe root phase −2x mod p. No such prime hits a retained site, because two different full offsets at one root differ by at most 110.

## From the phase table to one parameter

At each modulus the 4×5 table of residues is constant, depends only on the row, or depends only on the column. Write each table as b_p+u_(p,i)+v_(p,j) with u_(p,0)=v_(p,0)=0 and apply CRT separately to b, each u_i, and each v_j. With M the product of all used primes, choose representatives in [0,M), set
```
B_ij = b + u_i + v_j + (12i+2j)M,
p_ij,x(t) = M t + B_ij + 2x,     x retained at (i,j).
```
The shifts are additive in row and column. The ranges of origins are disjoint: inside a row consecutive columns are separated by more than M, and consecutive rows remain separated even from the last column of the preceding row. M>110, so the blocks and their 280 linear forms are all distinct. At primes dividing M every retained form is nonzero by the specified phases. At other primes the leading coefficient is invertible and there are at most 280 forbidden parameter classes, fewer than p, because all primes ≤280 were included. This proves joint admissibility. Every skipped odd site within each block already has a compositeness guard. Under Dickson's conjecture, for large parameters making the 280 forms prime, all 20 blocks occur simultaneously as consecutive-prime blocks, making the entire observed-versus-rejected matrix arithmetic.

## Sharp extra-prime count for common screening through 19

Even allowing the common phases at 13,17,19 to vary, no scheme can use six fresh primes for all accepted corners when all 19 envelope sites must survive the common screening. At 13,17,19 the possible common phases are respectively {9}, {4,7,8,12,15}, {9,10,13,16,17}. For each of the 25 choices and each corner, the exact per-corner lower bound can be computed without coupling root phases: for primes 23–53 choose at most one residue class avoiding that corner's retained points, minimizing the number of guards plus uncovered singletons. Every prime greater than 55 can pay at most one hole. In each phase choice at least one accepted corner requires seven; the minimum of the 25 maximal costs is seven. Allowing arbitrary phases on different corners in this lower bound makes it valid for the additive-grid architecture. The explicit seven-prime grid attains it.

```js
const L=["4336","4354","4516","4534"],R=["326436654","362436654","542436654","546632454","564632454"];
const A=["10111","01111","11000","01111"],base=[3,5,7,11],Q=[13,17,19];
const pos=(w,x=0)=>[x,...Array.from(w,g=>x+=+g)];
const l=L.map(w=>pos(w)),r=R.map(w=>pos(w,16));
const union=X=>[...new Set(X)].sort((a,b)=>a-b);
const U=union(l.flat().concat(r.flat())), ph=Q.map(p=>Array.from({length:p},(_,i)=>i).filter(i=>U.every(x=>(i+2*x)%p)));
if(U.length!==19||JSON.stringify(ph)!=="[[9],[4,7,8,12,15],[9,10,13,16,17]]")throw Error("envelope");
const carrier=R=>Array.from({length:56},(_,x)=>x).filter(x=>base.every(p=>(824+2*x)%p)&&Q.every((p,i)=>(R[i]+2*x)%p));
const C=carrier([9,12,16]);
if(C.filter(x=>!U.includes(x)).join()!=="24,52")throw Error("outside");
const P=[281,283,293,307,311,313,317];
for(let i=0;i<4;i++)for(let j=0;j<5;j++){
 const ret=union(l[i].concat(r[j])), G=[24,52,...union(l.flat()).filter(x=>!l[i].includes(x)),...union(r.flat()).filter(x=>!r[j].includes(x))];
 if(G.length!==7||ret.length!==14||C.some(x=>!ret.includes(x)&&!G.includes(x)))throw Error("holes");
 for(let k=0;k<P.length;k++)if(ret.some(x=>(x-G[k])%P[k]===0))throw Error("hit");
 let E=[],w="";for(let g of (L[i]+R[j]).split("").map(Number)){let F=[g];for(let z of E)F.push(g=Math.abs(g-z));if(F.length===5)w+=F.pop();E=F;}
 if(E.join()!=="4,1,0,1"||Number(w==="111000011")!==Number(A[i][j]))throw Error("fiber");
}
const pop=x=>x.toString(2).split("1").length-1;
function minGuard(G,C){
 const H=C.filter(x=>!G.includes(x));
 let D=new Map([[0,0]]);
 for(let p of [23,29,31,37,41,43,47,53]){
  const B=Array.from({length:p},(_,i)=>i).filter(i=>G.every(x=>x%p!==i)).map(i=>H.reduce((m,x,j)=>x%p===i?m|(1<<j):m,0)).filter(x=>pop(x)>=2);
  let E=new Map(D);for(let [m,k] of D)for(let x of B){let n=m|x;if((E.get(n)??Infinity)>k+1)E.set(n,k+1);}D=E;
 }
 return Math.min(...[...D].map(([m,k])=>k+H.length-pop(m)));
}
let best=Infinity;
for(const t of ph[0])for(const s of ph[1])for(const u of ph[2]){
 const C=carrier([t,s,u]);let need=0;
 for(let i=0;i<4;i++)for(let j=0;j<5;j++)if(A[i][j]==="1")need=Math.max(need,minGuard(union(l[i].concat(r[j])),C));
 best=Math.min(best,need);
}
if(best!==7)throw Error("guard lower bound");
```
