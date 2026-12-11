# The transpose schedule forces square-root memory by separators, and no more by this method

For a fixed base b and a fixed ordered representation bound R≥2, let an oblivious read-twice program on an m×m digit board read rows first and columns second. If its accepted numerical set has size at least b^(m²/2−o(m²)), then its width W satisfies
```text
log_b W ≥ (1/(8 floor(log_2 R)) − o(1)) m.
```
Conversely, optimizing the [exact carry-aware separator inequality](https://github.com/eliottcassidy2000/math/commit/ca459cedca250b150dbda108c1f493ce7a0fcffc) over **any** cut count and deletions cannot certify a lower bound larger than m+O(1) base-b memory digits at this density. Thus the method has sharp square-root order on this schedule. The ceiling is a limit of the method, not a construction of a bounded-representation set with that amount of memory. This is a restricted model relevant to [Erdős #40](https://www.erdosproblems.com/40), not a density theorem for arbitrary sets.

## A number of cuts that grows with the side

Write N=m² and L=floor(log_2 R). Split rows into J≥L consecutive balanced bands, with J fixed for the asymptotic. In the first pass one interval per band suffices. In the second pass use J intervals per column, one per band. The schedule graph therefore has exactly J components and K=J(m+1) intervals. No digits are deleted. Each component is a band, of at most m ceil(m/J) digits. The union of at most L varying components forms at most L runs in the numerical digit order. By the carry formula the log of the maximal sum alphabet is at most L m ceil(m/J)+L log_b 2.

Fixing all boundary states and using the independent swaps inside the slice now gives
```text
(K−1) log_b W ≥ log_b |A| − (1/2) log_b R
                 − (L/2) m ceil(m/J) − (L/2) log_b 2.
```
Take J=2L. More generally the coefficient of m from this balanced-band construction is (1−L/J)/(2J), maximized exactly at 2L. The fixed-K limitation in the earlier transpose discussion is therefore not a limitation on obtaining *any* meaningful bound.

For a rectangular r×c board, use horizontal bands if c≤r and vertical bands otherwise. For vertical bands the positional runs may repeat in each row, adding at most O_R(r) to the log alphabet, while the interval count is J(r+1). As both dimensions grow, the same argument forces at least (1/(8L)−o(1)) max(r,c) base-b digits of memory at size b^(rc/2−o(rc)).

## An upper ceiling for arbitrary cuts, including unbounded K

For K arbitrary parts of the schedule and any deleted coordinates, let U be the largest retained component's size. Mark every row containing a cut *inside its first-pass read* and every column containing one *inside its second-pass read*. A cut precisely between rows, between columns, or at the pass seam is harmless for this mark. Each marked strip costs at most m cells on the square and there are at most K−1 marks. Write B for their union, so |B|≤m(K−1).

In the remaining board each whole good row read is in a single program interval, and likewise each good column read. For component i let a_i be its assigned fraction of all rows that are good, and b_i its assigned fraction of all columns that are good. Each sum is at most one. The number u_i N of retained cells in that component **outside B** is at most a_i b_i N, hence Σ_i sqrt(u_i) ≤1. Also every u_i≤U/N. The total retained therefore satisfies
```text
N−D ≤ N Σ_i u_i + |B| ≤ sqrt(N U) + |B|.
```
This pays all boundary strips *once*, rather than placing an error inside a square root separately for every component. The separator expression already charges D base-b digits for deletions. Its alphabet term charges at least U/2, since the maximization allows the largest component alone and that support has at least b^U sums in its alphabet. Consequently
```text
D + U/2 ≥ N/2 + (sqrt(N)−sqrt(U))²/2 − |B|
        ≥ N/2 − m(K−1).
```
Even at the largest allowed finite size |A|≤sqrt(2R) b^(N/2) (by counting every ordered pair among fewer than 2b^N sums), the separator rearrangement cannot certify log_b W>m+log_b(2)/(2(K−1)) for K≥2. The same argument on r×c replaces m by max(r,c). K=1 carries no memory coefficient. This gives a ceiling on what that whole family of inequalities can show, not on W itself. The recent [pair-disagreement barrier](https://github.com/eliottcassidy2000/math/commit/8f69cf7ebb9b12cc9907570c5d8be68bad15c277) is distinct: it constructs codes with few swap components but many representations.

The archive crossover is [mixed-radix carry matching](https://github.com/eliottcassidy2000/math/commit/6b4c12668cd65b446a94d1ac784fb855d96012dc): absorb the cost at the actual interface before aggregating counts. Here whole read strips absorb the cut error, while the exact run alphabet measures the band construction.

## Exact geometry replay

The program checks the finite strip inequality with integer squares for 20,000 cut/deletion examples, plus 1,100 band schedules in both orientations.

```js
function audit(r,c,cut,del){
 const n=r*c,q=2*n;let piece=0,badR=new Set(),badC=new Set();
 if(cut.length!==q-1)throw Error("cut length");
 const a=new Int32Array(n),b=new Int32Array(n);
 for(let p=0;p<q;p++){
  if(p&&cut[p-1]){
   piece++;
   if(p<n&&p%c)badR.add(Math.floor(p/c));
   if(p>n&&(p-n)%r)badC.add(Math.floor((p-n)/r));
  }
  if(p<n)a[p]=piece;
  else{const u=p-n;b[(u%r)*c+Math.floor(u/r)]=piece;}
 }
 const H=Array.from({length:piece+1},(_,i)=>i);
 function root(x){while(H[x]!==x){H[x]=H[H[x]];x=H[x];}return x;}
 for(let i=0;i<n;i++)if(!del[i])H[root(a[i])]=root(b[i]);
 const sz=new Int32Array(piece+1),good=new Int32Array(piece+1);
 let retained=0,eg=0;
 for(let i=0;i<n;i++)if(!del[i]){
  const j=root(a[i]);sz[j]++;retained++;
  if(!badR.has(Math.floor(i/c))&&!badC.has(i%c)){good[j]++;eg++;}
 }
 const U=Math.max(...sz),loss=c*badR.size+r*badC.size;
 if(eg*eg>n*U||Math.max(0,retained-loss)**2>n*U||n-retained+U/2<n/2-loss)
  throw Error("finite compensation");
 return {sizes:[...sz].filter(Boolean).sort((x,y)=>y-x),pieces:piece+1};
}
let seed=16817;const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
let tests=0,bands=0;
for(let r=2;r<=11;r++)for(let c=2;c<=11;c++){
 const n=r*c;
 for(let z=0;z<200;z++){const v=1+z%10;const C=Array.from({length:2*n-1},()=>rng()%v===0),D=Array.from({length:n},()=>rng()%7<z%7);audit(r,c,C,D);tests++;}
 for(let vert=0;vert<2;vert++)for(let J=2;J<=(vert?c:r);J++){
  const group=p=>{const u=p%n,Row=p<n?Math.floor(u/c):u%r,Col=p<n?u%c:Math.floor(u/r);
   return Math.floor(J*(vert?Col:Row)/(vert?c:r));};
  const cut=Array.from({length:2*n-1},(_,p)=>p+1===n||group(p)!==group(p+1));
  const z=audit(r,c,cut,Array(n).fill(false));
  if(z.pieces!==J*((vert?r:c)+1)||z.sizes.length!==J||
   Math.max(...z.sizes)!==(vert?r:c)*Math.ceil((vert?c:r)/J))throw Error("band count");
  bands++;
 }
}
if(tests!==20000||bands!==1100)throw Error("check count");
console.log({tests,bands});
```
