# All-width optimal bit-reversed chambers: the two-rail proof

The [finite lattice chart](https://github.com/eliottcassidy2000/math/commit/d1a123b7b86c4966f1d440bf239534f6255d87a1) is positive at **every** power-of-two width. Its unrestricted optimal height is quasipolynomial, with the same leading logarithm as [Littlewood's multiplicative construction](https://github.com/eliottcassidy2000/math/commit/2dcc2713227f7dc11fb867a3b8bfe59edc24aece):
    
    log_2 H_(2^m) = (1/2)m^2 + O(m log m).

Thus polynomial height is impossible for this entire prescribed sign chamber, even if the tape is not built using multipliers. This is not a lower bound for realizing a delay using some other sign chamber, nor a statement about actual consecutive primes.

## The stronger induction

Use the earlier signed recursion and pivots p_N(t): repeatedly clear the highest set bit of t until it fits in 0..N−t−1. Work on the formal linear triangles before enforcing positivity. Denote the nonnegative pivot orthant at width N by C_N, regarded via the unimodular chart as a cone of triangles. A clamped right neighbor is the next cell in its row, or the same cell at the endpoint. Define J_N X by giving its pivots the values at the clamped right neighbors of the pivots of X. We prove simultaneously:

1. Every cell of X in C_N is nonnegative.
2. For X in C_N, at every cell i of every row, (J_N X)_i >= X_i + |X_next−X_i|.

The width-one claims are immediate. At width N=2L let P,Q be the smaller triangles on the two rails of the even-depth rows: row 2r interleaves P_i,Q_i from their respective row r. The intermediate row 2r+1 interleaves U_i=Q_i−P_i and V_i=Q_i−P_(i+1), with the last U retained. These formulas hold formally by the prescribed signs, and one more step gives the smaller signed derivatives of P,Q. Put q=p_L(r). The large pivot at time 2r is 2q. At 2r+1 it is 2q+1 except when r=L−1, when the row is a singleton. Indeed q is a submask of r and L−r−1 is its bitwise complement within the L digit range, so q cannot equal that last index unless both are zero. Thus P has the even pivots of X, and Q has the pivots of J_L P plus the odd pivots of X. For X in C_N, the smaller induction gives P in C_L, Q−P in C_L, and Q_i>=P_next at every cell (the extra odd pivot vector is nonnegative). All even and odd rows of X are therefore nonnegative.

To prove the second claim, let W=2Q−P. It lies in C_L, as does Q−P. The even-depth rails of Y=J_N X are **Q and R=J_L W**. For the first rail, the next cell after a large even pivot is Q at the same site. For the second rail, the next cell after the odd pivot V_q is U_(q+1); solving for the new second rail gives 2Q_(q+1)−P_(q+1). The last singleton gives 2Q−P at its lone index, precisely the clamp. Use the smaller inequality R_i>=W_i+|W_next−W_i|. With dP=P_next−P_i and similarly dQ,dW, all signed changes of P and Q−P have the same prescribed sign or are zero. Hence |dW|>=|dP|. Now check the larger rows (compare Y cell to X cell plus the absolute jump to its clamped neighbor):
    
- At an even-depth P cell, equality holds: Q_i=P_i+|Q_i−P_i|.
- At an even-depth Q cell, the threshold is 2Q_i−P_next, bounded by W_i+|dP|. At the final Q cell the clamp only needs Q_i<=W_i.
- At an odd-depth U cell, after adding Q_i to both sides, the threshold is W_i+|dP| (or W_i at the final U).
- At an odd-depth V cell, after adding Q_next, the threshold is 2 max(Q_i,Q_next)−P_next. On an increase this is W_next. On a decrease it is W_i−dP. Both are at most W_i+|dW|.

This closes the induction. In particular positive pivots give strictly positive entries: the coordinate at row t contributes an all-one row at that depth, and all other contributions are nonnegative. The finite chart now gives the coordinatewise minimum (all pivot coordinates equal to one), exact height for any joint residue vector, and the height enumerator for all widths. The height is the last cell: each P is dominated by Q, and Q has its own last cell as maximum by induction. Every unit pivot column contributes a positive last weight: an odd column lies in Q, and an even column contributes through Q at least its contribution through P. At width 1024 the exact height is 5,777,029,421 and at width 2048 it is 792,086,153,688.

## A positive block matrix forces large height

Write K_N=J_N−I. In rail coordinates (P,D) with D=Q−P, the calculation above gives the following formal operator identity:

    K_(2L) = [ 0     I     ]
             [ K_L   2 K_L ].

The use of (P,D) rather than (P,Q) makes this matrix positive on C_L × C_L. For the minimal tape X_(2L), the rail pair is (X_L,J_L X_L), because both large pivot subsequences are all ones. Let ell_N be the rightmost input coordinate and g_m(k)=ell_(2^m) K_(2^m)^k X_(2^m), so H_(2^m)=g_m(0). On a rail pair ell_(2L)(P,D)=ell_L(P)+ell_L(D).

For k>=1 the lower-right block of the k-th power is at least (2K_L)^k in the cone order, so g_m(k)>=2^k g_(m−1)(k+1), using D=(I+K_L)X_L. Also K_(2L)^2 has both diagonal blocks >=K_L, and the upper-right block of K_(2L) is I. For k even take the top-left block of the paired powers; for k odd first apply K_(2L) and use D>=X_L. This proves g_m(k)>=g_(m−1)(floor(k/2)), hence g_m(k)>=1 for 0<=k<2^m.

Now H_(2^m)=2H_(2^(m−1))+g_(m−1)(1). For b=ceil(log_2 m), iterate the first inequality down to width 2^b; the last k is m−b<2^b for m>=2, so the last g is at least one. This gives log_2 H_(2^m) >= (m−1−b)(m−b)/2. Littlewood's explicit positive witness has height 2^(m(m+1)/2), giving the upper bound and the claimed leading term.

## Exact replay

The script checks the stronger J inequality on 1,209,295 entries of unit-pivot columns through width 128 and evaluates the all-ones tape through width 2048.

```js
function s(t,i){if(!(t&1))return i%2?-1n:1n;return (i%2?1n:-1n)*s(t>>1,i>>1)}
function p(n,t){let j=t;while(j>=n-t)j^=1<<Math.floor(Math.log2(j));return j}
function inv(y){const n=y.length,arr=Array(n);arr[n-1]=[y[n-1]];for(let t=n-2;t>=0;t--){const a=arr[t+1],b=[0n];a.forEach((v,i)=>b.push(b.at(-1)+s(t,i)*v));arr[t]=b.map(x=>x-b[p(n,t)]+y[t]);}return arr;}
let checks=0;
for(let n=1;n<=128;n*=2){
  for(let k=0;k<n;k++){
    const X=inv(Array.from({length:n},(_,i)=>i===k?1n:0n));
    const Y=inv(X.map((x,t)=>x[Math.min(x.length-1,p(n,t)+1)]));
    X.forEach((x,t)=>x.forEach((a,i)=>{
      const b=x[Math.min(i+1,x.length-1)];
      if(a<0n||Y[t][i]<a+(a>b?a-b:b-a))throw Error([n,k,t,i]);
      checks++;
    }));
  }
}
console.log(checks);
for(let n=1;n<=2048;n*=2) {
 const R=inv(Array(n).fill(1n));console.log(n,String(R[0].at(-1)));
}
```
