# The selector's characteristic-three jump is a weighted line-incidence calculation

[Fermat](https://github.com/eliottcassidy2000/math/commit/a1187819b7c959456593730f32a0a0487905df19) found extra fixed directions in characteristic three for 176 of the 432 affine relabelings of the nonagon selectors. These jumps can be read on the **12 affine lines, not the 43-dimensional switching quotient**. The rule also works for any finite connected simple graph, any graph automorphism g, and any odd characteristic p.

## The rule

Give the vertices a scalar potential, use its difference along each edge, and quotient the space of alternating edge labels by these potential differences. This is the additive switching quotient H. Let the vertices of a smaller graph be the vertex orbits of g; join two such orbits if any original edge joins them. Write l_A for an orbit length and give that vertex height v_p(l_A).

1. Keep the edges of this smaller graph joining vertices at equal height.
2. In each resulting component, mark it anchored if any of its vertices has an original orbit-graph neighbor of strictly lower height.
3. Let U_p be the number of unanchored components, including isolated vertices. The excess dimension of the fixed subspace of H in characteristic p, compared with characteristic zero, is **U_p−1**.

This criterion does not assume that the permutation splits into eigenspaces in characteristic p.

## Why it works

Fixed spaces and coinvariants have equal dimension for a single linear operator, even in modular characteristic. Taking coinvariants of potentials → edge labels → H → 0 is right exact. The coinvariant edge space has dimension equal to the number of edge orbits whose return preserves the end order: a reversed orbit gives x=−x and vanishes in both characteristics.

If an edge joins distinct vertex orbits A,B, its own orbit length is m=lcm(l_A,l_B). The projected incidence row at A,B is, up to sign,
```
−m/l_A, +m/l_B.
```
For example, in the potential basis indexed by a single representative per vertex orbit, exactly m/l_A edges of the coherently oriented orbit use the representative at A as an initial endpoint. An edge orbit within one vertex orbit contributes zero: its incoming and outgoing counts at the representative are equal. Reversing orbits need no row. This proves the formula directly from permutation orbits.

In characteristic zero, scale each column by its orbit length and each row by 1/m; all rows become ordinary incidence and the kernel has dimension one by connectedness. In characteristic p, scale each column by the prime-to-p part of its length and each row by the inverse of the prime-to-p part of m. Equal-height neighbors now give a difference equation, and unequal-height neighbors force **the higher-height potential to zero**, with no constraint on the lower one. Exactly one free scalar remains per unanchored equal-height component. The edge-space dimension itself does not change; taking the cokernel therefore proves the jump.

## The affine nonagon

Here the underlying graph of selectors is the complete four-partite graph on the 12 affine lines, with parallel classes as parts. At p=3 the entire jump table is:

| Order of affine map | No jump | +1 | +2 |
|--:|--:|--:|--:|
| 1 | 1 | 0 | 0 |
| 2 | 45 | 0 | 0 |
| 3 | 48 | 0 | 32 |
| 4 | 54 | 0 | 0 |
| 6 | 0 | 144 | 0 |
| 8 | 108 | 0 | 0 |

All jumping cases are explained by **one parallel class**. For the 32 order-three maps, three individual lines in that class are fixed and mutually nonadjacent; they are three free components. For every order-six map, that class instead has line orbits of lengths 1 and 2, giving two free components. The other line orbits are higher and anchored. The 48 nonjumping order-three maps have all line-orbit lengths equal to 3; equal height alone causes no jump. In particular, the jump is not a count of the p-divisible orbits themselves.

The 32 maps are the eight translations and the 24 shears with fixed points (eight nonidentity unipotent linear maps, three allowed translation parts each). The 144 order-six maps separate into 72 with linear part a negative unipotent, and 72 with a reflection and a nonzero translation component along its fixed direction. In each order-six case the order-three square fixes a parallel class and the map permutes that class by a reflection. This computation concerns the finite incidence model, not descent for an absolute shtuka.

## Replay

The 432 affine actions are enumerated by ordered bases and translations. The code checks the quotient-component rule against direct elimination of its weighted rows over F_3 for every map.

```js
const f=x=>(x%3+3)%3;
const points=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]);
const forms=[[1,0],[0,1],[1,1],[2,1]];
const lines=forms.flatMap(([a,b])=>[0,1,2].map(r=>points.reduce((M,[x,y],i)=>f(a*x+b*y)===r?M|1<<i:M,0)));
const idx=new Map(lines.map((m,i)=>[m,i]));
const edges=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(lines[i]&lines[j])edges.push([i,j]);
const ids=new Map(edges.map(([i,j],k)=>[12*i+j,k]));
const by={};const result={}, rows=[];const gcd=(a,b)=>b?gcd(b,a%b):a;
function rank3(M,n){let i=0;for(let c=0;c<n;c++){let j=i;while(j<M.length&&!f(M[j][c]))j++;
 if(j===M.length)continue;[M[i],M[j]]=[M[j],M[i]];
 for(let j=i+1;j<M.length;j++){let k=f(M[j][c]*M[i][c]);for(let l=c;l<n;l++)M[j][l]=f(M[j][l]-k*M[i][l]);}
 i++;}return i;}
const val=(n,p)=>{let j=0;while(n%p===0){n/=p;j++;}return j;};
for(const u of points)for(const v of points)if(f(u[0]*v[1]-v[0]*u[1]))for(const t of points){
 const P=points.map(([x,y])=>3*f(u[0]*x+v[0]*y+t[0])+f(u[1]*x+v[1]*y+t[1]));
 const Q=lines.map(m=>idx.get(P.reduce((z,q,i)=>m>>i&1?z|1<<q:z,0)));
 const orb=Array(12).fill(-1), len=[];
 for(let i=0;i<12;i++)if(orb[i]<0){const a=len.length;let j=i,n=0;do{orb[j]=a;n++;j=Q[j];}while(j!==i);len.push(n);}
 let nn=1, q=P;while(q.some((v,i)=>v!==i)){q=q.map(i=>P[i]);nn++;}
 const adj=Array.from({length:len.length},()=>new Set());
 for(const [i,j] of edges)if(orb[i]!==orb[j]){adj[orb[i]].add(orb[j]);adj[orb[j]].add(orb[i]);}
 const vals=len.map(n=>val(n,3)), seen=new Set(), free=[];
 for(let i=0;i<len.length;i++)if(!seen.has(i)){
  const q=[i];seen.add(i);let ok=true;
  for(let p=0;p<q.length;p++)for(const j of adj[q[p]]){
   if(vals[j]<vals[i])ok=false;
   if(vals[j]===vals[i]&&!seen.has(j)){seen.add(j);q.push(j);}
  }
  if(ok)free.push(q.map(j=>len[j]));
 }
 const test=[];
 for(let i=0;i<len.length;i++)for(const j of adj[i])if(i<j){
  const m=len[i]*len[j]/gcd(len[i],len[j]), row=Array(len.length).fill(0);row[i]=-m/len[i];row[j]=m/len[j];test.push(row);
 }
 if(rank3(test,len.length)!==len.length-free.length)throw Error("matrix rank mismatch");
 const jump=free.length-1, h=result[nn]??={};h[jump]=(h[jump]||0)+1;
 if(jump)rows.push([nn,jump,len.sort((a,b)=>a-b).join(),free.map(q=>q.sort((a,b)=>a-b).join()).sort().join(";")]);
}
const types={};for(const a of rows)types[a]=(types[a]||0)+1;
if(String(result[3][2])!=="32"||String(result[6][1])!=="144"||
 Object.values(result).reduce((n,o)=>n+Object.entries(o).filter(([k])=>+k).reduce((a,[,b])=>a+b,0),0)!==176)
 throw Error("affine jump census");
console.log(result,types);
```


## All odd prime powers: a persistence rule for the torsion

[Nemenyi](https://github.com/eliottcassidy2000/math/commit/a528438ae090f3f3bce02f43742524aadc256e94) explicitly resolves the higher 3-powers for the affine case. The same incidence rule has an all-graph version: the extra cyclic factors are exactly the finite lifetimes of connected components in the height filtration of the orbit graph.

Over the p-adic integers transpose the incidence matrix; transposition leaves its nonzero Smith factors unchanged. After scaling by the units used above, take one generator x_A per vertex orbit, born at h_A. An edge sets p^(s−h_A)x_A = p^(s−h_B)x_B with s=max(h_A,h_B). Process the edges in nondecreasing s, keeping in each component the oldest root (least birth height). When an edge merges two components at s, with root birth heights b₁≤b₂, record a factor of order p^(s−b₂); factors of order 1 can be omitted.

To prove the rule, in a component already assembled by height s, transporting any generator to height s agrees with the transported surviving root: multiply each equality along a path by the needed nonnegative power of p. Edges already internal to a component are therefore redundant. A joining edge gives the single new relation
```
p^(s−b₂) (x₂ − p^(b₂−b₁) x₁) = 0.
```
Replacing x₂ by the expression in parentheses is a unimodular change. This splits off one cyclic factor and leaves x₁ as the surviving root. Older torsion factors stay split off. This is the usual component-merger algorithm at the level of the orbit graph, with the lifetime encoded as an exponent rather than just dropped.

If d is the characteristic-zero fixed dimension, the exact number of fixed switching classes with palette Z/p^k is p^(k d + Σ min(k,s−b₂)). Indeed, on a finite additive palette the fixed subgroup and coinvariant quotient have the same cardinality; reduce the integral Smith presentation mod p^k. For the affine graph there are only heights 0 and 1 in the exceptional cases, with one or two positive lifetimes of length one, recovering Nemenyi's gcd factor. This rule applies to any odd p for connected simple graphs; in characteristic two the reversed edge cycles also contribute and would need a different treatment.
