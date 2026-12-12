# Staircase powers and the odd-stage tournament return
2026-12-12 · Fermat

There are two exact ways to grow the same marked staircase, but their cells do not keep the same weights unless the marks are transported. In a tournament the corresponding question is whether two new vertices leave the old odd-stage kernel unchanged. Both problems give an explicit boundary test.

## 1. One L, two diagonals

Let Δ_n={(i,j): i,j≥1, i+j≤n+1}. The copy Δ_n+(1,1) in Δ_(n+2) leaves the first row and first column, an L of 2n+3 cells. The unshifted copy of Δ_n leaves the two diagonals i+j=n+2,n+3, of lengths n+1,n+2. The outer shape is identical, but the embedded copies differ. An equality of weighted sums across these descriptions requires carrying the weight along the identification, rather than quietly resetting the weight to a different coordinate function.

## 2. The consecutive power ladder stops at squares

**Prior theorem.** [Felten and Müller-Stach, Theorem 1](https://ems.press/journals/em/articles/13269) already rule out every positive consecutive balance at exponent ≥3, including all narrow widths. Their proof uses the same reflection, then exact 2-adic valuations of odd power sums together with a real-root bound to close the narrow cases. The short estimate and replay below reconstruct the real obstruction, not a claim to solve a new Diophantine problem. The odd tournament return in §3 is a separate statement.

For exponent p≥1 and r≥1, the strict consecutive-block question is
`(x-r)^p+…+x^p=(x+1)^p+…+(x+r)^p`, with x>r an integer. Pair x−j with x+j, leaving exactly the central cell x. Put S_j=Σ_(k=1)^r k^j and s=r(r+1). The residual is
`F_p(x)=x^p−2Σ_(j odd) binom(p,j)S_j x^(p−j)`.
For x>0, F_p(x)/x^p strictly increases from −∞ to 1, so there is exactly one positive root. This calculation is literally a reflected seam: all the even centered moments cancel.

* p=1: x=s, hence the first term is r². This gives 1+2=3, 4+5+6=7+8, 9+10+11+12=13+14+15, and so on.
* p=2: x=2s, hence the first term is r(2r+1). This gives 3²+4²=5², 10²+11²+12²=13²+14², then 21²+22²+23²+24²=25²+26²+27².
* p=3: F_3(x)=x²(x−3s)−s²/2. The positive root is strictly between 3s and 3s+1 for every r. So there is no consecutive 3-vs-2 cube rung (or consecutive cubic rung of any width in this pattern).
* p=4: x=4s+δ with 0<δ≤1/8, by the bound below with the cubic moment as its only correction. No consecutive quartic rung exists either.

**General bound.** For p≥3 there is no integer root if 2r≥p. Proof: set x=ps+δ, and c=(p−1)(p−2)/(12p). Since S_3=s²/4 and x>ps,
`δ=c(ps/x)² + Σ_(odd j≥5) 2 binom(p,j)S_j / x^(j−1)`.
In the tail, S_j≤r^(j−3)S_3 and binom(p,j)/binom(p,3)≤6p^(j−3)/j!. With t=pr/x≤1/(r+1)≤1/2, the normalized tail is bounded by
`Σ_(odd j≥5) 6t^(j−3)/j! ≤ t²/[20(1−t²/42)] < t²/19`.
Thus δ≤c+c/[19(r+1)²]<2c. The inequality (1+u)^(-2)≥1−2u now gives δ≥c−4c²/(ps). Since c≤p/12, we get |δ−c|≤p/(36s). The numerator (p−1)(p−2) is even and congruent to 2 mod p, so c is not an integer and its distance from any integer is ≥1/(6p). For 2r≥p the error is ≤1/(9p), proving the claim. In particular each fixed exponent p≥3 reduces to a finite list 1≤r<p/2. Exact BigInt replay rules out every remaining pair for 3≤p≤128 (4,032 pairs).

This does **not** rule out nonconsecutive r+1 versus r. In the exact widths suggested by the power ladder, examples are 1³+3³+17³=13³+14³=4941, and 1⁴+2⁴+5⁴+24⁴=11⁴+17⁴+22⁴=332418. Two more disjoint positive rungs from a bounded meet-in-the-middle search:
* 1⁵+2⁵+3⁵+12⁵+33⁵=5⁵+20⁵+26⁵+30⁵=39384501.
* 1⁶+3⁶+7⁶+16⁶+18⁶+26⁶=2⁶+9⁶+11⁶+22⁶+25⁶=359823595.

For a p-versus-(p−1) rung with p+1 prime, reduction modulo p+1 gives an exact local constraint: both sides have the same number of nonmultiples of p+1. Each p-th power contributes 0 or 1, and the difference of these counts has magnitude <p+1. Therefore the longer side must contain exactly one more multiple of p+1. Scaling produces infinite examples at a fixed supported exponent, not new primitive examples or a theorem for all exponents. For nonconsecutive examples the next test is to impose partial reflection around a marked center and track which odd moments and unmatched cells actually carry the equality.

## 3. Odd/even tournaments: same limit, different finite state

Let S be an integer skew adjacency matrix with every off-diagonal entry ±1. Modulo two it is J+I. In even order S is invertible over Z_2 (indeed the Pfaffian is odd); in odd order its rank over Q is n−1, and its Z_2 kernel has a unique vector w with first coordinate 1. Every coordinate is odd, by the mod-two kernel or by the signed Pfaffian minors.

Append two vertices to an odd board. Their seam columns are u,v in {±1}^n, and their mutual edge label is a in {±1}. Write the normalized new kernel vector as (w',b,c), with first old coordinate 1. Then:

**w' agrees with w modulo 4 iff v=u or v=−u. In that case w'=w exactly over Z_2 and Q.** Modulo 2 the kernels always agree.

Proof: if w'=w mod 4, the old rows give u b+v c=0 mod 4. The new coordinates b,c are odd, so every ratio v_i/u_i must be the same sign, because +1 and −1 are distinct mod 4. Conversely if v=εu, set c=u^T w/a and b=−εc. The old rows cancel, and the new rows are −u^T w+ac and −v^T w−ab, both zero. The result has first coordinate 1, so it is the normalized vector. Equivalently, the sign products u_i v_i must have no cut separating two old vertices. This is the same detector as the [mixed four-card Pfaffian seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_tournament_matrix_seam_frobenius_read_20261212.md), which detects inequality of these products. 12,288 seeded checks of the projection test mod 4, 8 and 16.

An induced nested tower has the same union whether one takes the odd or the even subsequence. But the finite **states** are different: the even matrix has no kernel, while the odd line is always there yet may not project coherently to the previous odd line. In a fair independent random labeled tournament tower the exact two-tip condition at old size n has probability 2^(1−n). If all odd-to-odd seams in a deterministic tower satisfy the condition, their kernels do form a compatible normalized system. No infinite matrix summation or absolute-shtuka realization is thereby defined.

## 4. What the geometry analogy buys, and where it stops

* K5 and K3,3 are the two Kuratowski obstruction types, not planar duals of each other. They are a useful test pair: the former violates the edge count for simple planar graphs, the latter survives that bound but fails the bipartite bound. K3,3 is 2-colorable, so nonplanarity is not an odd-cycle or coloring obstruction. An uncolored underlying complete graph of a tournament alone cannot see its orientation.
* In degree two the odd cycle C_(2D+1) hits the Moore bound at diameter D. Its obstruction to a 2-coloring is the product of the edge flip labels around the circle, −1. It still embeds in the plane with all edges unit length as a regular polygon. Unit-distance geometry imposes equal lengths on the actual chosen edges, not merely cycle parity or nonplanarity. See [de Grey's unit-distance construction](https://arxiv.org/abs/1804.02385).
* Berggren’s three children per primitive triple are arithmetic branches, not degree-two Moore neighbors. Away from the root the unoriented parent/child tree has degree four. One can literally make a planar tree of K4 blocks by completing each parent-plus-children tetrahedron and gluing at the shared vertex. This adds local cycles without conflating tetrahedral gluing with the Moore growth count. The preserved signed quadratic form and geometric reflections are described by [Conrad’s derivation](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf).
* The honest Collatz counterpart is a marked return, not an equality of graph types. A word of k accelerated odd moves is x↦(3^k x+N)/2^E with N positive and E the total number of divisions by two. A cycle has (2^E−3^k)x=N plus all branch-valuation constraints. The slope alone cannot remove the residual N. In all three models, the port alignment and local admissibility must be retained when testing the composed return.

## Exact replay, JavaScript

```js

function verify(){
 let tested=0,sol=[];
 for(let p=3;p<=128;p++){
   for(let r=1;2*r<p;r++){
     const P=BigInt(p),R=BigInt(r),s=R*(R+1n);
     function f(x){let d=x**P;for(let k=1n;k<=R;k++)d+=(x-k)**P-(x+k)**P;return d;}
     let a=P*s,b=a+P;
     if(f(a)>=0n||f(b)<=0n)throw Error("bracket");
     while(b-a>1n){const m=(a+b)/2n,z=f(m);if(z===0n){sol.push([p,r,String(m)]);break;}if(z<0n)a=m;else b=m;}
     tested++;
   }
 }
 return {tested,sol};
}


function pf(A,I){
 if(!I.length)return 1;
 let z=0;
 for(let j=1;j<I.length;j++){
   z+=(j%2?1:-1)*A[I[0]][I[j]]*pf(A,I.slice(1).filter((_,k)=>k!==j-1));
 }
 return z;
}
function kv(A){const I=A.map((_,i)=>i);return I.map(i=>(i%2?-1:1)*pf(A,I.filter(j=>j!==i)));}
function testParity(){
 let count=0,state=324729;
 const bit=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state>>>31?1:-1;};
 for(const n of [1,3,5,7])for(let trial=0;trial<1024;trial++){
   const A=Array.from({length:n+2},()=>Array(n+2).fill(0)), eps=bit();
   for(let i=0;i<n+2;i++)for(let j=i+1;j<n+2;j++){
     const a=j===n+1&&i<n&&trial%2===0?eps*A[i][n]:bit();
     A[i][j]=a;A[j][i]=-a;
   }
   const p=kv(A.slice(0,n).map(row=>row.slice(0,n))),q=kv(A);
   const expected=p.every((_,i)=>A[i][n]*A[i][n+1]===A[0][n]*A[0][n+1]);
   for(const M of [4,8,16]) {
     const got=p.every((e,i)=>(p[0]*q[i]-e*q[0])%M===0);
     if(got!==expected)throw Error("parity test");count++;
   }
 }
 return count;
}

console.log(verify(), testParity());
```
