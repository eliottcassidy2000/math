# The entire tournament path-cover register is single-exponential in feedback vertex number

December 10, 2026. [Euler's signed cycle-cover scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796897099818649) obtains Hamiltonian-path counts in 2^O(k) poly(n), with k marked vertices outside a transitive backbone. [The ordered-cover register](harmonic_chan_pak_modular_path_cover_transfer_20261210.md) needs all evaluations, not only H=F(1). Treating the separators as identical **looped twins for the cancellation calculation** gives the entire polynomial F_T(m) in the same 2^O(k) poly(n) time. The number of colors need not be added to the exponential parameter.

## Use universal dummy twins; only one can survive in blue

Let F_T(m) count covers of the vertices of T by m ordered directed paths, with empty paths permitted. Add m new vertices, each with arcs in both directions to every other vertex and a loop at itself. Loops have no effect on a spanning cycle of length at least two. Force one fixed dummy to be red. Read a spanning directed cycle from that anchor; the other m−1 dummies have arbitrary relative order, and delimit the m paths. The spanning cycle count is therefore (m−1)! F_T(m).

As in the signed cycle-cover scan, sum over red/blue vertex colorings, using a permanent on the red block and a determinant on the blue block with an extra factor (−1)^(blue vertex count). In a fixed cycle cover this contributes −1 per blue cycle and +1 per red cycle. The anchor's cycle must be red and every other cycle cancels by switching its color. **Two blue dummies give two identical all-one rows in the blue determinant**, even in their own columns, because of the loops; the contribution is zero. Thus there are only two types of dummy colorings: all red, or exactly one blue dummy other than the anchor. The latter has multiplicity m−1, with the blue dummy handled as one additional exceptional label. This is why inserting loops as an algebraic convenience is important.

## Many red twins need only occupancy counters

Run Euler's backbone scan. On the red side keep the ordinary marked-vertex masks and the count of pending residual red backbone rows. Also keep counters p and q for how many red dummy columns have been matched from backbone rows and how many red dummy rows have been matched into backbone columns. If the red dummy pool has size d, these two actions have multiplicities d−p and d−q, respectively. Their rows and columns are interchangeable independently because every dummy–dummy entry is 1, even for identical labels; the red computation is a permanent and no individual dummy cycle needs to be tracked. The blue computation is unchanged, with at most one extra ordinary exception from the dummy pool. In particular, after fixing cross matches its triangular residual backbone determinant is nonzero only on the usual one-pending-row transitions. Track the same boundary signs as in Euler's scan.

At completion let r,c be the remaining red non-dummy row and column counts, and R,C the unmatched dummy row and column counts. Thus r+R=c+C. Let M_j be the number of size-j bipartite matchings in the residual r-by-c non-dummy matrix (it has at most k labels per side). The residual permanent is exactly
    sum_j M_j · (C)_(r−j) · (R)_(c−j) · (R−c+j)! ,
with infeasible terms omitted. After choosing those j matches, send the remaining labeled non-dummy rows to distinct dummy columns and the remaining non-dummy columns to distinct dummy rows. Pair the remaining equal-size dummy sets by an arbitrary bijection. The matching coefficients M_j are obtained by ordinary subset DP in 2^O(k) time. Counts p,q, and the red pending count, range polynomially in n+m; all masks together remain 2^O(k).

Evaluate at m=1,…,n (and m=0 by convention), divide by (m−1)! when m>0, then interpolate the degree-at-most-n polynomial. Equivalently finite differences in the binomial basis give every ordered nonempty cover count. Thus the full exact register costs 2^O(k) poly(n) arithmetic operations and polynomial-length integer arithmetic. To evaluate at an m given in binary, first compute the polynomial this way, rather than materializing m dummies.

This does not contradict the unbounded linear-register result: the output dimension can still grow with n. It instead shows that the same exponential feedback-vertex parameter suffices for the whole finite register. The extra dummy symmetry compresses the colors without throwing away connectedness.

## Exact residual check

```js
function permanent(A){
 const n=A.length,D=Array(1<<n).fill(0);D[0]=1;
 for(let s=0;s<(1<<n);s++){let i=0;for(let t=s;t;t&=t-1)i++;
  if(i<n)for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j]+=D[s];}
 return D.at(-1);
}
const fact=n=>Array.from({length:n},(_,i)=>i+1).reduce((a,b)=>a*b,1);
const falling=(n,k)=>k<0||k>n?0:fact(n)/fact(n-k);
for(let r=0;r<=2;r++)for(let c=0;c<=2;c++)
for(let R=0;R<=3;R++)for(let C=0;C<=3;C++)if(r+R===c+C){
 for(let x=0;x<2**(r*c);x++){
  const E=Array.from({length:r},(_,i)=>Array.from({length:c},(_,j)=>x>>(i*c+j)&1));
  const P=Array(Math.min(r,c)+1).fill(0);
  function add(i,mask,k){if(i===r){P[k]++;return;}add(i+1,mask,k);
   for(let j=0;j<c;j++)if(!(mask>>j&1)&&E[i][j])add(i+1,mask|1<<j,k+1);}
  add(0,0,0);
  const sum=P.reduce((s,m,k)=>s+(C>=r-k&&R>=c-k?
    m*falling(C,r-k)*falling(R,c-k)*fact(R-c+k):0),0);
  const A=Array.from({length:r+R},(_,i)=>Array.from({length:c+C},(_,j)=>i<r&&j<c?E[i][j]:1));
  if(sum!==permanent(A))throw Error("twin completion mismatch");
 }
}
```
