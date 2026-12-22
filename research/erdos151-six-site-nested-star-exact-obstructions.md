# Six-site nested star resets: the exact square-and-leaves obstruction

Status: exact finite theorem for the frozen-link subproblem of Erdős #151, not a solution of the unrestricted conjecture.

## Setup

Let L be a triangle-free simple link with n≤6 vertices. Every present edge uv has a fixed color b in {0,1}. A spoke word x is legal when no edge has x_u=x_v=b. Assume at least one legal word exists. Let M be an independent set of k=2 or 3 named vertices. A reset is a legal word constant on M. This is exactly the nested-star gate of [Neményi](https://github.com/eliottcassidy2000/math/commit/f4a6c57b084a3bfa0210a8b7ec0b2a52930d3187) and the [seven-site forest result](https://github.com/eliottcassidy2000/math/commit/d48001efbef73ea640d22a6598f8fd1ef49abe43).

## Exact result

For n≤5 a reset exists. For n=6, with three marked vertices 0,1,2, a reset fails if and only if, up to a mark-preserving permutation and global color swap, the link consists of precisely the six edges

    03:0  04:1  15:0  25:1  35:1  45:0.

It is a square 0-3-5-4-0 with two leaves 1 and 2 attached at the opposite vertex 5. The two marked-leaf paths 0-3-5-1 and 0-4-5-2 have colors 010 and 101, respectively. They forbid the respective constants, while other legal spoke words exist. The graph has no further triangle-free edges consistent with mark independence. All 36 labelled color configurations in this orbit fail; all other 55,869 legal configurations admit a reset.

For two marked vertices 0,1, a reset fails iff the link contains one of these edge-colored subgraphs, up to mark-preserving permutation and global complement:

    02:0 03:1 14:0 15:1 24:1 35:0
    02:0 03:1 14:0 15:1 24:1 25:0 34:0

The first is C6 with two marked endpoints and two oppositely colored length-three paths. The second is the two-square domino: 0-2-4-3-0 and 1-4-2-5-1 share edge 24. The paths 0-2-4-1 (010) and 0-3-4-2-5-1 (10101) forbid both constants. There are 24+48 edge-minimal labelled obstructions, and 312 failures overall among 173,753 legal links. The two-mark obstruction histogram by present edges 6/7/8 is 24/144/144.

For either mark count a successful six-site reset has Hamming distance at most 5 from any preexisting legal word, and 5 is attained. Every obstructed link can be made resettable by changing one of its frozen edge colors: the number of such choices for k=2 is 5 (48 cases), 6 (168), or 7 (96); for k=3 it is always 6. This changes a link edge, hence is a *third*-level repair request which may have other triangle obligations; it is not a claim that it is safe in the full host.

## Replay and correctness

Use all labelled vertices, pin marks at the first k labels, and for each permissible pair enumerate absent/0/1. Skip an addition exactly when the endpoints already share a neighbor. Each edge removes precisely the assignments with both endpoint bits equal to its edge color. Use a bitset containing all 2^n assignments; a zero bitset prunes all extensions. At a leaf the two constants are tested by their union mask. For a bad leaf test every single edge deletion: if every deletion admits a constant, the leaf is inclusion-minimal (monotonicity). Every failure contains an inclusion-minimal failure with a nonempty legal set by deletion. Canonicalize the minimal edge list by mark permutations, unmarked permutations, and complement. This proves the iff statements, independent of any sampling.

The following standalone JS (Node or browser) reproduces the complete counts and representative list. A triple mark is fixed independent, not required to have any other geometric relationship.

```js
function census(n,k) {
 const E=[]; for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) if(j>=k) E.push([i,j]);
 const full=(1n<<BigInt(1<<n))-1n; let cm=0n;
 for(let x=0;x<1<<n;x++) if((x&((1<<k)-1))===0 || (x&((1<<k)-1))===(1<<k)-1) cm|=1n<<BigInt(x);
 const kill=E.map(([i,j])=>[0,1].map(b=>{let z=0n;for(let x=0;x<1<<n;x++)if(((x>>i)&1)===b&&((x>>j)&1)===b)z|=1n<<BigInt(x);return z}));
 const adj=Array(n).fill(0),a=[],mins=new Map(),hist={},byEdge={};let legal=0,bad=0,maxReset=0;
 function perms(v){return v.length===0?[[]]:v.flatMap((x,i)=>perms(v.filter((_,j)=>j!==i)).map(y=>[x,...y]))}
 const PP=perms(Array.from({length:k},(_,i)=>i)).flatMap(u=>perms(Array.from({length:n-k},(_,i)=>i+k)).map(v=>u.concat(v)));
 function rec(t,mask) {
  if(!mask)return;
  if(t===E.length) {
   legal++;let target=mask&cm;
   if(target){
    if(n===6){let A=[],B=[];for(let x=0;x<1<<n;x++){if((mask>>BigInt(x))&1n)A.push(x);if((target>>BigInt(x))&1n)B.push(x)}
     for(let x of A)maxReset=Math.max(maxReset,Math.min(...B.map(y=>(x^y).toString(2).replace(/0/g,"").length)))}
    return;
   }
   bad++;byEdge[a.length]=(byEdge[a.length]||0)+1;
   let minimal=true,repairs=0;
   for(let j=0;j<a.length;j++){let m=full;for(let i=0;i<a.length;i++)if(i!==j)m&=~kill[a[i][0]][a[i][1]];
    if(!(m&cm))minimal=false;
    if(m&cm&~kill[a[j][0]][1-a[j][1]])repairs++;
   }
   hist[repairs]=(hist[repairs]||0)+1;
   if(minimal){let best=null;for(let p of PP)for(let f=0;f<2;f++){let s=a.map(([z,b])=>{let [i,j]=E[z];return [Math.min(p[i],p[j]),Math.max(p[i],p[j]),b^f].join("")}).sort().join(",");if(best===null||s<best)best=s}mins.set(best,(mins.get(best)||0)+1)}
   return;
  }
  rec(t+1,mask);const [i,j]=E[t];if(adj[i]&adj[j])return;
  adj[i]|=1<<j;adj[j]|=1<<i;
  for(let b=0;b<2;b++){a.push([t,b]);rec(t+1,mask&~kill[t][b]);a.pop()}
  adj[i]^=1<<j;adj[j]^=1<<i;
 }
 rec(0,full);return {n,k,legal,bad,mins:[...mins],hist,byEdge,maxReset}
}
for(let n=3;n<=6;n++)for(let k=2;k<=Math.min(3,n);k++)console.log(census(n,k));
```

The legal-word assumption is essential. In the graph extension setting an existing legal exterior coloring and currently legal exterior star supply it. The independent marks and triangle-free link follow from the K4-free host when the marked neighbors form a common port at the original center.

## Archive bridges

- [Marked Moore adjacency via signed domino deletions](https://github.com/eliottcassidy2000/math/commit/7305446fc9a5f0628fbc81bfeaeeff87747c8e77): naming two sites is the first way to see the adjacency hidden by the determinant. Here naming two marks reveals the domino which is not the generic square-and-leaves triple obstruction.
- [Chan–Pak mirror alternating-path Fourier support](https://github.com/eliottcassidy2000/math/commit/89cb8a5e4270f457e1f8e434fc97548bdf459803): signed alternating paths, not the unmarked count, survive the spin sum. The two named path words give literal mutually incompatible reset clauses.
- [Wild ternary square/cube seminormalization ladders](https://github.com/eliottcassidy2000/math/commit/edfe54cc9ddd41538ddb62eb1e70b56774a3a41b): the first stable marginal need not be the final stable comparison; the next repair must work at the actual obstructing edge layer. Here all six-site obstructions have a third-level edge recoloring repair but the legality of that move in the larger exterior is separate.

The next target is to make the two marked path obstructions simultaneously discharge their third-level obligations. This result enlarges the previously unconditional five-site nested gate by one exterior neighbor except for explicit named obstructions.
