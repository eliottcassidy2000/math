# Strict staircase tiling seams: factorial over the integers, Catalan after thresholding

**Status: proved for marked binary matrix halves and their arithmetic contraction.** Endpoints of the *output* may be unlabelled independently, but their row/column roles remain. Nothing here asserts multiplication on naked metagraph nodes or constructs an absolute shtuka.

Use the [two-tiling chart](https://github.com/eliottcassidy2000/math/commit/ab014b69067e413f5c763086cc79a491d05b814c), with the diagonal of each input frozen at zero. A seam is the matching that identifies the middle ports of two such boards; in their separate coordinates write it as a permutation matrix P. It is independent data, not a change to either input tiling. Let U be the strict upper staircase, U_ij=1 for i<j, zero otherwise. Use the two fixed inputs U,U and vary only P. Then C=UPU is the arithmetic two-step path table.

## 1. Exact cost of forgetting the seam

**Theorem.** For every m≥1, the m! relative matchings give m! different outputs even after completely forgetting the output row labels and column labels separately. Consequently the worst-case fixed-length side information for determining such an output from the two separate input boards is exactly ceil(log₂(m!)) bits, including when the two input diagonals are forbidden. This is about sufficient encoding length, not the complexity of graph recognition.

Write C_ij = # {a>i : p(a)<j}. Consecutive rows weakly decrease coordinatewise, and consecutive columns weakly increase coordinatewise. Therefore sorting the row sums downward and the column sums upward restores C from its row-and-column permutation orbit. Ties are literal identical rows or columns, because the entries are nonnegative and the rows and columns are nested. This works also for any fixed threshold of C. After restoring C, for 2≤a≤m, 1≤b<m take the mixed difference

    P_ab = C_(a−1,b+1) − C_(a,b+1) − C_(a−1,b) + C_(a,b).

The missing column on rows a≥2 and the missing first row are forced by the permutation row and column sums. Thus every P is recovered even though U is singular and has no loops. The same difference within *marked* output coordinates works modulo every integer >1, with completion by row and column sums in that ring. It is integer positivity/order, not the difference, that recovers forgotten output coordinates; no claim that unlabelled modular tables suffice.

For the diagonal-erasure warning, at m=3 the one-based images (3,2,1) and (3,1,2) agree everywhere off the output diagonal, yet C_22 is respectively 1 and 0. Thus freezing input diagonals at zero is harmless for the factorial witness; erasing output loops is not. The same examples coincide over F₂ if the differing diagonal is thrown away.

## 2. Exact loss through any single threshold

**Theorem.** For 1≤t≤m, the number of distinct unlabelled output tables 1[C≥t] is the Catalan number Cat_(m−t+1). In particular Boolean multiplication keeps Cat_m classes rather than m!. This count applies to the fixed staircase pair, not all pairs of binary matrices.

Reverse the seam row order and replace each seam column value b by m+1−b. Let Q_r be the t-th largest value among the first r entries of the transformed permutation for r≥t. For i=m−r the threshold row detects Q_r by its first passing column; if none passes then Q_r=1. The read observes r=0,…,m−1, with r=m already determined by m,t. Precisely, the row passes at column j iff Q_r>m+1−j. Rows for r<t are zero. Thus readout is equivalent to the nondecreasing sequence Q_t,…,Q_m. It obeys

    r−t+1 ≤ Q_r ≤ m−t+1,     Q_m = m−t+1.

Every such sequence occurs: reserve the t−1 largest symbols for the first t−1 entries, and realize Q_t,…,Q_m as prefix maxima of a permutation of the remaining s=m−t+1 symbols. For any prescribed nondecreasing maxima M_k≥k, put M_k at each increase and the least previously unused number below the maximum otherwise. At a flat step that number exists since at most k−1 have been used and M_k≥k. The admissible sequences are counted by Cat_s: draw s up-steps and s right-steps with the height of the k-th right-step equal to M_k. The inequalities say the path never falls below the diagonal. Sorting restores the threshold table from its unlabelled orbit by the same nested-rows argument.

## 3. What this says about tensor gluing

The same two zero-diagonal tilings give an exact three-level contrast: independently remembered inputs give no relative seam; a single threshold forgets all but one Catalan-path profile; the integral contraction remembers the entire permutation, even without the two final endpoint orders. The restoring operation is mixed finite difference after monotone ordering, not trying to reconstruct arbitrary matrix labels. For a Frobenius transport model, this is a concrete test: keep the shared identification through the contraction, and distinguish preserving a residue **on marked outputs** from recovering the marks themselves. It does not imply height control or compatibility across primes for a global arithmetic object.

## Exact finite replay

Node-compatible JS, no dependencies. Checks all 46,233 permutations through m=8, with independent row and column scrambling, mixed-difference recovery, all threshold counts, and the first diagonal-erasure collision.

```js
function* perms(a,k=0){if(k===a.length){yield a.slice();return}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];yield* perms(a,k+1);[a[i],a[k]]=[a[k],a[i]];}}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const need=(b)=>{if(!b)throw Error("check failed")};
const sum=a=>a.reduce((s,x)=>s+x,0);
const cat=(n)=>{let a=1;for(let i=1;i<=n;i++)a=a*(n+i)/i;return Math.round(a/(n+1))};
let total=0, drop=null;
for(let n=1;n<=8;n++){
const I=Array.from({length:n},(_,i)=>i), full=new Set(), thresh=I.map(()=>new Set()), masked=new Map();
for(const p of perms(I.slice())){
const C=I.map(i=>I.map(j=>p.slice(i+1).filter(b=>b<j).length));
const r=I.map(i=>n-1-i).sort((i,j)=>sum(C[j])-sum(C[i]));
const s=I.map(i=>(i+1)%n).sort((a,b)=>sum(I.map(i=>C[i][a]))-sum(I.map(i=>C[i][b])));
need(same(C,r.map(i=>s.map(j=>C[i][j]))));
const got=I.map(()=>I.map(()=>0));
for(let a=1;a<n;a++)for(let b=0;b<n-1;b++)got[a][b]=C[a-1][b+1]-C[a][b+1]-C[a-1][b]+C[a][b];
for(let a=1;a<n;a++)got[a][n-1]=1-sum(got[a]);
for(let b=0;b<n;b++)got[0][b]=1-sum(got.slice(1).map(x=>x[b]));
need(got.every((row,i)=>row.every((x,j)=>x===+(p[i]===j))));
full.add(JSON.stringify(C));
for(let t=1;t<=n;t++)thresh[t-1].add(C.flat().map(x=>+(x>=t)).join(""));
const key=C.flatMap((row,i)=>row.filter((_,j)=>i!==j)).join(",");
if(masked.has(key)&&!drop)drop=[n,masked.get(key),p];
masked.set(key,p);total++;
}
need(full.size===I.reduce((z,i)=>z*(i+1),1));
need(thresh.every((s,t)=>s.size===cat(n-t)));
console.log(n,full.size,thresh.map(s=>s.size).join(","));
}
console.log("total",total,"first diagonal-erasure collision",JSON.stringify(drop));
```
