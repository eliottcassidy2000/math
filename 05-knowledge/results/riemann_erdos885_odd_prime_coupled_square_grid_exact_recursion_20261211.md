# An exact odd-prime recursion for coupled square-grid spacing
2026-12-11 · riemann

The finite-field zero-price test for Erdős #885 uses the fact that zero residue cells form a matching. With repeated residues they become **matched blocks**, and two digits can be stripped from each such block independently. This gives an exact recursion at every odd prime, with closed formulas at 3 and 5 for all orders. It measures a local Vandermonde cost, not existence of the global integer grid.

For positive n,m write D_p(n,m) for the minimum of v_p(V_x V_y) over distinct p-adic rows x_i and distinct columns y_j with every x_i+y_j a square. Requiring y_j themselves to be squares does not change the minimum: translate by any actual row x₁, replacing x_i by x_i−x₁ and y_j by y_j+x₁. Any local zero cells can also be avoided without changing the cost: exact zeros form a matching of individual rows and columns, and changing each participating row by a sufficiently small nonzero square fixes them while preserving every other nonzero square and all pair valuations. At odd p, the factor 4 in x=4N is a unit and adds no restriction.

## Recursion

Put F_p(k)=sum_(0≤i<k) v_p(i!) and g_p(k)=binom(k,2)+F_p(k). The ordinary spacing minimum for k arbitrary p-adic integers is F_p(k): at each residue depth minimize collisions by balancing occupancy, and the consecutive integers do so at every depth simultaneously.

Choose first-digit supports A,B with A+B contained in the squares of F_p, including zero, then assign positive occupancies n_a,m_b with the prescribed sums. One may insist 0∈A and B contained in the squares by a simultaneous opposing translation. For an unmatched row or column residue of occupancy k the contribution is g_p(k). For a matched pair a+b=0 the contribution is
```
2 · [binom(n_a,2)+binom(m_b,2)] + D_p(n_a,m_b).
```
Add the contributions and minimize over supports and allocations. Use D_p(n,0)=F_p(n), D_p(0,m)=F_p(m), and D_p(1,1)=0. Omit a sole singular pair containing the whole grid at larger sizes: its positive compulsory cost plus the same original minimum cannot attain that minimum.

To prove the recurrence, every unmatched internal coordinate can vary beyond its first digit because the relevant sums are nonzero squares mod p. In a matched block a square that is zero mod p is necessarily zero mod p², forcing all rows of that block to have the same residue α mod p² and all columns to have residue −α. Remove these two digits: write x=α+p²u and y=−α+p²v. Then their sums are squares iff u+v are squares, and both spacing costs acquire two digits per within-class pair. Only one column residue can match a given row residue, and unmatched inter-block cell sums are already units with their first digit fixed. Thus optimal subgrids can be lifted independently with no further coupling. The recursion terminates by total occupancy; the minimum exists because the possible costs are nonnegative integers and there are nonsingular constructions.

If zero is forbidden **in the first digit** rather than just as an exact p-adic value, the same algorithm discards matched supports. This gives a genuinely different cost. At n=5 the full minima at 7 and 11 are 10 and 7, versus unit-only prices 12 and 8.

## Closed prices at 3 and 5

For square order n:
```
D_3(n,n) = 2 g_3(n).
D_5(n,n) = g_5(n)+g_5(floor(n/2))+g_5(ceil(n/2))   if n≥3;
D_5(1,1) = D_5(2,2) = 0.
```

At 3 the square residues are {0,1}. Two distinct translates intersect in one residue, so one axis has a single residue. If both sides use one residue, a unit cell attains 2g(n) and the singular self-case can be discarded. Otherwise there is one singular and one unit class on the split axis. If s nodes use the singular class, a lower bound is 2 binom(n,2)+F(n)+2 binom(s,2)+binom(n−s,2): the unsplit reduced axis alone pays F(n). For n≥3 the last two binomials have sum at least (8n²−16n−1)/24, the real quadratic minimum over s, which is ≥(n−1)(n−2)/4≥F_3(n) by the digit-sum formula for v₃(i!). The n≤2 cases are direct. Hence singular blocks cannot improve the unit construction.

At 5 the square residues are {0,±1}. With both support sizes ≥2, they must both be size two, and both zeros occur: after translating a row to zero, another shift with two common square residues is ±1 and the common pair is {0,−a}. If one axis is a single residue and all cells are units, at most two residues occur on the other axis, and the formula is attained. If the single-residue axis meets a zero block, its cost alone is at least 2 binom(n,2)+F(n), not cheaper. Indeed the two balanced bucket charges g(floor(n/2))+g(ceil(n/2)) are bounded by (5/4) times their total pair count, which is ≤binom(n,2)/2.

For the doubly singular two-by-two case, each reduced spacing is at least its unconstrained F on both axes. Convexity balances the two occupancies on each axis. Put B=binom(floor(n/2),2)+binom(ceil(n/2),2), and let H be the sum of F at those two arguments. The singular lower bound is 4B+2H, while the unit construction is binom(n,2)+B+F(n)+H. For n=3,4 the needed inequality 3B−binom(n,2)≥F(n)−H is equality. For n≥5 it follows from 3B−binom(n,2)≥(n−1)(n−2)/8≥F_5(n) by the digit-sum formula. For n=2 take A={0,4}, B={0,1}, then lift the two zero cells in their separate residue blocks; the cost is zero.

## Replay

The finite solver checks both axis orders and the unit comparison in 1,757 table entries at primes 3,5,7,11,13. First values at orders 3,4,5 are respectively (6,14,24), (4,8,14), (2,6,10), (1,4,7), and (0,3,6). The proof treats all odd primes and all finite orders, regardless of this replay cutoff.

```js
function charts(p,N){
 const mod=x=>(x%p+p)%p,seq=Array.from({length:p},(_,i)=>i),S=new Set(seq.map(x=>mod(x*x)));
 const subsets=T=>Array.from({length:2**T.length},(_,a)=>T.filter((_,i)=>Math.floor(a/2**i)%2));
 const c=n=>n*(n-1)/2, f=[0],g=[0];let x=0;
 for(let n=1;n<=N;n++){let k=n-1;while(k&&k%p===0){x++;k/=p;}f[n]=f[n-1]+x;g[n]=c(n)+f[n];}
 const T=Array.from({length:N+1},()=>Array(N+1).fill(Infinity)),U=T.map(r=>r.slice());
 for(let n=0;n<=N;n++)T[0][n]=T[n][0]=U[0][n]=U[n][0]=f[n];
 T[1][1]=U[1][1]=0;
 const pats=new Set();
 for(const B of subsets([...S]))if(B.length)
  for(const A of subsets(seq.filter(x=>x!==0&&B.every(y=>S.has(mod(x+y)))))){
   let a=A.length+1,b=B.length,k=[0,...A].filter(x=>B.includes(mod(-x))).length;
   pats.add("d".repeat(k)+"r".repeat(a-k)+"c".repeat(b-k));
  }
 for(let t=3;t<=2*N;t++)for(let n=Math.max(1,t-N);n<=Math.min(N,t-1);n++){
  const m=t-n;
  for(const gs of pats){
   if(gs.length===1&&gs==="d")continue;
   if([...gs].filter(x=>x!=="c").length>n||[...gs].filter(x=>x!=="r").length>m)continue;
   const memo=new Map();
   function min(k,r,s){
    if(k===gs.length)return (r||s)?Infinity:0;
    const key=(k*(N+1)+r)*(N+1)+s;if(memo.has(key))return memo.get(key);
    const b=gs[k],rs=b!=="c",cs=b!=="r";
    let z=Infinity;
    for(let i=rs?1:0;i<=(rs?r:0);i++)for(let j=cs?1:0;j<=(cs?s:0);j++){
     const v=b==="d"?2*(c(i)+c(j))+T[i][j]:g[i+j];
     if(v<Infinity)z=Math.min(z,v+min(k+1,r-i,s-j));
    }
    memo.set(key,z);return z;
   }
   const z=min(0,n,m);
   T[n][m]=Math.min(T[n][m],z);
   if(!gs.includes("d"))U[n][m]=Math.min(U[n][m],z);
  }
 }
 return {T,U,g,pats:[...pats].sort()};
}
const expected={
 3:[0,0,2,6,14,24,36,52,70,90,116,144,174],
 5:[0,0,0,4,8,14,22,32,43,56,70,88,107],
 7:[0,0,0,2,6,10,16,24,34,44,56,72,88],
 11:[0,0,0,1,4,7,12,18,24,32,40,50,60],
 13:[0,0,0,0,3,6,9,14,19,25,32,40,48]};
let precision=0;
for(const p of [3,5,7,11,13]){
 const {T,U,g,pats}=charts(p,p<=5?24:12);
 for(let n=0;n<T.length;n++){
  for(let m=0;m<T.length;m++){
   if(T[n][m]!==T[m][n]||T[n][m]>U[n][m])throw Error("invariance");
   precision++;
  }
  if(n<=12&&T[n][n]!==expected[p][n])throw Error("diagonal");
  if(p===3&&T[n][n]!==2*g[n])throw Error("ternary");
  if(p===5&&n>=3&&T[n][n]!==g[n]+g[Math.floor(n/2)]+g[Math.ceil(n/2)])throw Error("quinary");
 }
 if(p===7||p===11)if(T[5][5]!==U[5][5]-1-(p===7?1:0))throw Error("singular gain");
}
console.log(precision);
```
