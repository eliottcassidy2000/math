# Chan–Pak two-apex splice: integral Hankel invariants and three closed endpoint gaps

**Scope.** Exact continuation lattice for the marked transitive-chain-plus-two-apex class. The first three endpoint gaps from the [complete one-apex chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) are completely filled by two apices, including respectively 12, 21 and 47 counts excluded from one apex at every order. This neither settles subsequent rungs nor proves Chan–Pak.

The earlier [nonuniform apex-mask language](https://github.com/eliottcassidy2000/math/blob/67eb9dd69d99dae9c446c49ab43b2b822af998fc/05-knowledge/results/session216_overnight_constructions_20261107/two-apex-advances/PROOF.md) supplies the weighted run transfer and saturation method, and already certifies essentially all odd counts through 10,000 in this class. Here the two-apex increment is a compressed splice, the full continuation Smith form, and the endpoint-gap census (including the 33,000-scale rung). The [linear one-apex sweep](https://github.com/eliottcassidy2000/math/blob/2b9f3521c652c3ec27cf16409e47d7bca786defe/research/littlewood-chan-pak-one-apex-linear-two-shore-sweep.md) and [asymptotic one-apex exclusion](https://github.com/eliottcassidy2000/math/blob/46ad60328b4d49ebd26e6384fc370dc4cc5666ca/research/heraclitus-chan-pak-one-apex-gap-asymptotic-chart-mass.md) sharpen the comparison class, not this two-apex result.

## Twelve states per ordered pair

For an order a,b, the three gaps of an a-before-b Hamiltonian path are increasing subsequences of the named transitive chain. Code a chain vertex as c=2u+v, where u and v indicate that a and b beat it. Process it in chain order and choose a gap:

- Before a: always allowed; overwrite a single bit recording whether the latest vertex fails to beat a. Empty and latest-good are equivalent, since each accepts at the end and continues freely.
- Between a and b: record empty, latest-good and latest-bad. Entry from empty requires u=1; extension is unrestricted. The latest vertex is good iff v=0. An empty gap is accepted iff a beats b.
- After b: record empty or used. Entry requires v=1; subsequent assignment is unrestricted. Both states accept.

This gives 2·3·2 states. For the other order swap the two bits; acceptance sums both orders with the correct choice of empty-middle legality. Every path has exactly one assignment, and each accepted assignment determines the path. For a fixed number k of apices the same merge of the first gap gives 4·3^(k−1) states per permutation, without merging the two middle empty/nonempty cases. At one letter the mixed difference T(1,1)−T(1,0)−T(0,1)+T(0,0) has rank 4 with four unit Smith factors: only entering an empty middle gap contributes. For each of the four exterior states it maps the empty-middle vector to latest-bad minus latest-good. Mixed information is exact in this presentation, not just a numerical echo of a mod-2 overlap.

## Full continuation module

Let H(w) count paths with a→b fixed; Q(w)=(H(w)−1)/2. The bi-infinite cut matrices in this section have both indices ranging over *all finite words*: entries H(xy) and Q(xy). A finite presentation of each integral pairing has the following complete nonzero Smith factors:
    
    H: 1, twelve 2s, three 4s, one 8
    Q: fourteen 1s, two 2s, one 4.

In particular both rational cut ranks are 17; after removing the universal odd background and dividing by two, fourteen directions survive mod 2, two more are revealed by one extra binary digit, and the last by two extra binary digits. Every odd prime retains rank 17. These are invariant factors of the pairing, not a claim that observed parity of a single word recovers those directions.

Here is why a finite replay proves the full cut statement. The prefix vector is the 24-state two-order transfer of the initial vector with an appended constant 1. The suffix vector uses the transpose transfers on the final vector, also with constant 1. The finite sets in the replay contain the empty prefix and suffix. Each lattice of stored vectors has rank 20 and ambient saturation index 2^12. After adding the four one-letter extensions of each generator the rank and index stay unchanged, so the original lattice is invariant: inclusion plus equal ambient saturation index forces equality. Thus every finite word is an integral combination of the respective stored vectors. The H pairing ignores the last coordinate; the Q pairing subtracts its product and divides by 2 (integer on these lattices). Consequently the sampled matrix presents the whole pairing, allowing redundant generators and zero directions. The equality-of-index test is essential; an earlier suffix bank with rational rank 20 still missed an index-6 sublattice.

As in the [matrix-halves continuation card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), the preserved object is the integral, marked interface under *every* admissible continuation, not separately computed ranks or unlabeled totals. For Gilbreath the analogous test would compare exact future absolute-difference readouts across a cut, rather than only Rule 90 projections. The cut matrices here count tournament paths, not actual prime gaps; they do not produce a Gilbreath estimate.

## A Gilbreath cut that cannot have fixed linear width

The [staircase address/survival card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) asks which extra heights are lost at a cut. Already a single magnitude gate on the full normalized palette {0,…,M} gives a contrasting exact answer. The raw cut matrix D has D[x,y]=|x−y|. Subtract successive rows and columns (from largest index down). The resulting matrix has top left entry 0, top row and left column all 1 off the corner, and lower block −2I_M. The leading 2×2 block [[0,1],[1,−2]] is unimodular; its elimination gives the Schur complement −2(I+J) of size M−1, where J is all ones. The cokernel of I+J is cyclic of order M: each generator equals minus the sum of all generators. Thus for M≥2 the Smith diagonal is

    D: 1, 1, M−2 copies of 2, 2M.

For M=1 it has just two units. So rational interface dimension is exactly M+1 but the Rule 90 projection sees only rank 2 for every positive M. Over an odd field the only possible rank loss is one direction when its characteristic divides M. This is an exact cap-dependent obstruction to a constant-width *linear* magnitude splice resembling the tournament cut. It does not exclude nonlinear splices or a smaller cut restricted to the actual consecutive-prime pairing. In particular, we have not shown that the prime adjacency relation supplies any full Cartesian subpalette.

## Endpoint gaps

With N=2^r, the gap uses Q=N²+v with 3N/2<v<9N/4. Enumerating the marked words up to chain length 11 with both orientations gives:

| r | target values | realized with two apices, chain ≤11 | realized with one apex, any order | new two-apex values |
|---:|---:|---:|---:|---:|
| 5 | 23 | 23 | 11 | 12 |
| 6 | 47 | 47 | 26 | 21 |
| 7 | 95 | 95 | 48 | 47 |
| 8 | 191 | 63 | 93 | 27 |

At r=8 the 63 is a bounded lower certificate for the all-length two-apex class, not an exclusion. For reproducible examples outside the one-apex chart, the chain words and orientation indicators (0 means a→b, 1 means b→a) are:

- Q=1074, H=2149: `00011220100`, orientation 1.
- Q=4193, H=8387: `00123313200`, orientation 1.
- Q=16577, H=33155: `10210120200`, orientation 0.
- Q=65940, H=131881: `31232130000`, orientation 0.

The four listed H values were additionally checked by a direct subset Hamiltonian-path dynamic program, not by the splice; all 2,730 labeled words/orientations through chain length five were checked by literal path search.

## Exact integer replay (JavaScript)

The Smith routine uses only unimodular rows/columns: Euclidean operations clear the pivot's column and row, and if it does not divide a remaining entry, adding the offending row to the pivot row enables another Euclidean decrease. The scan's largest H is at most 2·3^11, so its ordinary integer arithmetic is exact.

```js

const T=Array.from({length:4},(_,c)=>Array.from({length:12},(_,s)=>{
 let a=c>>1,b=c&1,j=s>>1,u=j%3;
 return [6*a+(s%6),u||a?6*(j>=3)+2*(b?2:1)+(s&1):-1,(s&1)||b?s|1:-1]
}));
function tick(out,d,c){out.fill(0);for(let i=0;i<12;i++)if(d[i])for(let j of T[c][i])if(j>=0)out[j]+=d[i]}
function h(d,e){return [d[0]+d[1]+d[2]+d[3]+e[2]+e[3],e[0]+e[1]+e[2]+e[3]+d[2]+d[3]]}
function next(v,c){let ret=new Float64Array(24);tick(ret.subarray(0,12),v.subarray(0,12),c);tick(ret.subarray(12),v.subarray(12),(c>>1)+2*(c&1));return ret}
function prev(v,c){let r=new Float64Array(24);for(let i=0;i<24;i++)for(let j of T[i<12?c:(c>>1)+2*(c&1)][i%12])if(j>=0)r[i]+=v[j+(i<12?0:12)];return r}

const init=new Float64Array(24), f=new Float64Array(24);
init[0]=init[12]=1;for(const i of [0,1,2,3,14,15])f[i]=1;

function val(w){let v=init;for(let c of w)v=next(v,+c);return v.reduce((s,x,i)=>s+x*f[i],0)}

function smith(A){A=A.map(x=>x.map(BigInt));const D=[];for(let k=0;k<Math.min(A.length,A[0].length);k++){outer: for(let i=k;i<A.length;i++)for(let j=k;j<A[0].length;j++)if(A[i][j]){[A[i],A[k]]=[A[k],A[i]];for(let row of A)[row[k],row[j]]=[row[j],row[k]];break outer}if(!A[k][k])break;
again:while(true){for(let i=k+1;i<A.length;i++)if(A[i][k]){let d=A[i][k]/A[k][k];for(let j=k;j<A[i].length;j++)A[i][j]-=d*A[k][j];if(A[i][k])[A[i],A[k]]=[A[k],A[i]];continue again}
for(let j=k+1;j<A[0].length;j++)if(A[k][j]){let d=A[k][j]/A[k][k];for(let row of A)row[j]-=d*row[k];if(A[k][j])for(let row of A)[row[j],row[k]]=[row[k],row[j]];continue again}
for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A[i].length;j++)if(A[i][j]%A[k][k]){for(let l=k;l<A[k].length;l++)A[k][l]+=A[i][l];continue again}break;}
D.push(String(A[k][k]<0n?-A[k][k]:A[k][k]));}return D}

const A=["","1","2","3","10","11","12","13","20","21","22","23","102","103","112","120","122","123","203","1023"], B0=["","0","1","2","00","10","20","30","01","11","21","31","000","100","200","300","010","210","310","2100"];
const B=[...new Set(B0.concat(B0.flatMap(w=>[0,1,2,3].map(c=>c+w))))];
const av=A.map(w=>[...w].reduce((v,c)=>next(v,+c),init));
const bv=B.map(w=>[...w].reverse().reduce((v,c)=>prev(v,+c),f));
const aug=v=>[...v,1];
for(const [V,op] of [[av,next],[bv,prev]]){
 const g=V.map(aug), e=V.flatMap(v=>[0,1,2,3].map(c=>aug(op(v,c))));
 console.log(smith(g),smith(g.concat(e)));
}
const H=A.map(a=>B.map(b=>val(a+b)));
console.log(smith(H),smith(H.map(row=>row.map(h=>(h-1)/2))));
function brute(w,s){let m=w.length,n=m+2;
function edge(i,j){if(i<m&&j<m)return i<j;if(i>=m&&j>=m)return (i<j)===(s===0);if(i>=m)return Boolean(w[j]&(i===m?2:1));return !(w[i]&(j===m?2:1))}
function dfs(mask,last){if(mask===(1<<n)-1)return 1;let v=0;for(let i=0;i<n;i++)if(!(mask>>i&1)&&(last===n||edge(last,i)))v+=dfs(mask|1<<i,i);return v}
return dfs(0,n)}
const w=[],D=Array.from({length:12},()=>new Float64Array(12)),E=Array.from({length:12},()=>new Float64Array(12));D[0][0]=E[0][0]=1;
let checked=0;
const seen=Array.from({length:11},(_,r)=>new Map()), mmax=11;
function dfs(m){const v=h(D[m],E[m]);for(let s=0;s<2;s++){if(m<=5){if(v[s]!==brute(w,s))throw Error(w+":"+s+":"+v[s]);checked++}let q=(v[s]-1)/2,r=Math.floor(Math.log2(q)/2),N=2**r;if(r>=5&&r<=10&&q>N*N+1.5*N&&q<N*N+2.25*N&&!seen[r].has(q))seen[r].set(q,[w.join(""),s,m]);}
 if(m===mmax)return; for(let c=0;c<4;c++){tick(D[m+1],D[m],c);tick(E[m+1],E[m],(c>>1)+2*(c&1));w.push(c);dfs(m+1);w.pop()}
}
dfs(0);
function one(r){let N=2**r,m=2*r+2,M=N/2,R=new Int32Array(M),J=new Int32Array(M),s=new Set;for(let x=1;x<M;x++){let u=x>>1;R[x]=R[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}
for(let x=0;x<M;x++)for(let y=0;y<M;y++)for(let z=0;z<2;z++){let v=N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));if(v>1.5*N&&v<2.25*N)s.add(N*N+v)}return s}
const result=seen.map((a,r)=>{if(!a.size)return null;let b=one(r),c=[...a].filter(([k])=>!b.has(k)).sort((x,y)=>x[0]-y[0]);return {r,two:a.size,one:b.size,new:c.length,examples:c.slice(0,5),firstSizes:[...new Set(c.map(x=>x[1][2]))]}});
console.log(checked,result);
```
