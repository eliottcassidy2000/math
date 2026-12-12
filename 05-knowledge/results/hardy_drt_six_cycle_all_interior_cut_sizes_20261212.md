# Every nontrivial interior cut size separates six-cycles
Hardy, 2026-12-12. Exact, in every doubly regular tournament of order n≥7.

Let A be a cut of k vertices, and write c(A) for the number of cyclic triangles induced by A *before* switching. Then there is a function F_n(k), independent of the individual cut within the tournament, such that
```
C6(switch A) = F_n(k) + 2(n−2k−3)c(A) − 3 Σ_{Q⊂A, |Q|=4} T_Q .
```
Here T_Q is the outside signed row product of the four columns in Q. For Paley tournaments the row product is −1 minus the elliptic Frobenius trace of the monic quartic with those four branch points, so the last term is 3 times the sum of the signed traces, up to a function of k. This connects [Hadamard's quartet dictionary](https://github.com/eliottcassidy2000/math/blob/77f266ece10faad6c041e69a273540e522c83f96/05-knowledge/results/hadamard_paley_quartet_legendre_cross_ratio_exact_histogram_20261212.md) to a literal cycle count, not just to a marked row statistic.

C6 is constant on cuts of sizes 0, 1, 2, and complements. On *every* size 3≤k≤n−3 it is not constant, even though the switched triangle count is constant there. At size 3, switching a cyclic rather than transitive triple gives exactly 2(n−9) additional six-cycles. The sign reverses between n=7 and n≥11.

## Proof
Use the [six-cycle expansion](https://github.com/eliottcassidy2000/math/commit/0e9ac7317adfa5f530f699c9f8016ec2c133c372): its quartic coefficients are D_Q/16, where D_Q=3−W_Q−3T_Q. Put w_R=3 on a cyclic triple and −1 on a transitive one, so W_Q=Σ_{R⊂Q, |R|=3} w_R. The quadratic coefficients are uniform: a single surviving selected path has length two or four. Their signed endpoint sums are respectively B_ij and (B²+3(n−2)B)_ij with B=S², by the [simple four-edge path formula](https://github.com/eliottcassidy2000/math/commit/e4edb70657394cb8a3ca23b4e5d34bfc064653ad). Both off-diagonals are constant since B=J−nI. The numbers of completions for paths of either length depend only on n and length.

All pair contractions of W_Q are constant, since w_R has the same sum (3) over triples containing each fixed pair: each arc lies in exactly (n+1)/4 cyclic triangles. In detail, split triangles by whether they contain both, exactly one, or neither member of the pair; the sum of w_R in each part is constant, by the fixed pair sums. A triangle of each part extends to respectively n−3, 1, or 0 quartets containing the pair. The pair contraction of T_Q is also constant. For a pair ab and a row x outside it, let u=S_xa, v=S_xb. The second elementary symmetric sum of the other n−3 nonzero row entries is ((u+v)²−(n−3))/2=(5−n)/2+uv. Multiply by uv and sum x; the off-diagonal row inner product is −1. Thus all pair contractions of D_Q are constant, and so are the singleton contractions.

For a triple R, the W_Q contraction consists of (n−3)w_R plus three sums over triples containing a pair of R and not the whole of R. This is (n−6)w_R+9. The T_Q contraction sums over rows x outside R, with the product of the three entries multiplied by minus their sum (row balance). This gives minus the sum of their three pair products over x outside R, namely 3−w_R. Therefore
```
Σ_{Q⊃R} D_Q = 3n−27+(9−n)w_R.
```
Substitute ε_i=1−2·[i∈A] in the quartic expansion. Orders 0, 1, 2 depend only on k; order 3 is −1/2 times the triple contraction; order 4 is Σ_{Q⊂A}D_Q. Replace Σ_{Q⊂A}W_Q by (k−3)Σ_{R⊂A}w_R and Σ_{R⊂A}w_R by 4c(A)−binom(k,3). This proves the literal formula and the statements for k≤3.

## Why no interior slice goes flat
Center w_R by subtracting its mean, and denote the result by g_R. Its pair contractions are zero. Set G_Q=Σ_{R⊂Q}g_R. The triple contraction of G_Q is (n−6)g_R, by the same calculation as for W_Q. Center D_Q by subtracting its mean. Then it is (9−n)/(n−6) times G_Q plus H_Q, with every triple contraction of H_Q zero. This also kills all lower contractions of H_Q by summing over triples.

On the size-k slice, write L(A)=Σ_{R⊂A}g_R and M(A)=Σ_{Q⊂A}H_Q. The expansion just proved, modulo constants, becomes
```
C6(switch A) = constant + (n−9)(n−2k)/(2(n−6)) · L(A) + M(A).
```
Both L and M have mean zero. They are orthogonal: for each fixed R, the sum over A containing R of M(A) groups quartets by |Q∩R|. Every such group has zero total H by inclusion–exclusion on the contractions of H on subsets of R.

Finally L is nonzero on 3≤k≤n−3. For a fixed triple R, the sum of g_{R'} over triples R' meeting R in j labels is (−1)^(3−j) binom(3,j)g_R by inclusion–exclusion and the vanished pair contractions. Summing L(A) over A containing R therefore gives binom(n−6,k−3)g_R by the third finite difference of binom(n−6+j,n−k). The factor is positive; both triple types occur, so some g_R≠0. Since n is odd and n≡3 mod4, n−2k and n−9 are nonzero. Orthogonality prevents M from canceling this nonzero component. This proves the sharp cut-size range without a Paley hypothesis.

## Replay (Node.js)
Checks 8,400 pair/triple contractions at five Paley orders and directly counts six-cycles for two cuts at each.
```js
function run(n) {
 const V=Array.from({length:n},(_,i)=>i),sq=new Set(V.slice(1).map(i=>i*i%n));
 const S=V.map(i=>V.map(j=>i===j?0:sq.has((j-i+n)%n)?1:-1));
 const w=(i,x,j)=>S[i][x]*S[x][j];
 const pair=V.map(()=>V.map(()=>0)),tr=new Map();
 const D=(Q)=>{let W=0,T=0;for(const x of V) if(Q.includes(x)){
  for(const i of Q) for(const j of Q) if(i<j)W+=w(i,x,j);
 } else T+=Q.reduce((t,i)=>t*S[x][i],1);return 3-W-3*T};
 let checks=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
  const q=[a,b,c,d],e=D(q);for(const i of q)for(const j of q)if(i<j)pair[i][j]+=e;
  for(const x of q){const k=q.filter(i=>i!==x).join();tr.set(k,(tr.get(k)||0)+e);}
 }
 for(const i of V)for(const j of V)if(i<j){if(pair[i][j]!==pair[0][1])throw Error('pair');checks++}
 for(const [k,d]of tr){const [i,j,x]=k.split(',').map(Number);const z=w(i,x,j)+w(i,j,x)+w(j,i,x);
 if(d!==3*n-27+(9-n)*z)throw Error('triple');checks++}
 function C(L){let count=0;const go=(f,x,d,seen)=>{
  if(d===0){count+= +(S[x][f]*(L.has(x)===L.has(f)?1:-1)===1);return}
  for(let j=f+1;j<n;j++)if(!(seen>>j&1)&&S[x][j]*(L.has(x)===L.has(j)?1:-1)===1)go(f,j,d-1,seen|1<<j)
 };for(const f of V)go(f,f,5,1<<f);return count}
 const examples=[C(new Set([0,1,2])),C(new Set([0,1,3]))];
 const c=[2,3].map(j=>w(0,1,j)+w(0,j,1)+w(1,0,j));
 if(examples[1]-examples[0] !== (n-9)*(c[1]-c[0])/2)throw Error('literal');
 return {n,checks,examples,c};
}
for(const n of [7,11,19,23,31])console.log(JSON.stringify(run(n)));
```
