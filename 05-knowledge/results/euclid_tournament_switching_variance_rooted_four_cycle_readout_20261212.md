# Switching a fixed tournament: blind means, sharp variance, complete four-cycle readout

This combines the [even-path expansion](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb) with the seam discussion's distinction between unconditional and conditional parity. Here the randomness is a uniform vertex switch of a *fixed labeled tournament*, not independent edges.

## What switching erases

Put S_ij=1 for i→j, -1 for j→i, and S_ii=0. For independent fair g_i in {-1,1}, send S to diag(g) S diag(g). A sign monomial on edge set F gets multiplied by the product of g_i over the odd-degree vertices of F. Therefore its switch average vanishes unless F is Eulerian. Only full even loops in the cycle expansion survive, and no nonconstant Hamilton-path mask survives. In particular every switching orbit has exactly the fair-edge mean for H and for each odd simple directed cycle count. For even m the extra mean is 2^(1-m) times the sum of sign products on its undirected simple m-cycles. This is a switch average, not a statement about individual members.

## The triangle variance sees the squared sign matrix

Signed wedges with the same unordered endpoints merge into one switch character. Exactly,

    C3(g) - E_g C3 = (1/4) sum_{i<j} (S^2)_ij g_i g_j,
    Var_g(C3) = (tr S^4 - n(n-1)^2)/32.

For odd n the off-diagonal entries of S^2 are odd, so the variance is at least n(n-1)/32. Equality holds exactly when S has a switch satisfying S^2=J-nI, the matrix form of a doubly regular tournament. For the nontrivial direction, at equality the off-diagonal entries of S^2 have absolute value one. Take a nonzero kernel vector, available for odd skew order. In a coordinate of maximum magnitude, the kernel equation achieves equality at every step of the triangle inequality. Thus all coordinates have the same nonzero absolute value. Switch by their signs to make this vector constant. Every off-diagonal entry is then +1, since the diagonal is -(n-1) and the row sum zero.

For even n variance zero holds exactly when S^2=-(n-1)I, equivalently S is a skew conference sign matrix. The odd-order bound is not claimed to be attained at orders lacking doubly regular tournaments.

## The rooted four-cycle sensor graph

Fix vertex 0 and compare signs to a reference tournament; write e_ij in F2 for relative edge reversals. Gauge e_0i to zero by vertex switches, leaving the free triangle bits t_ij=e_0i+e_ij+e_j0 for i,j nonzero. Full reversal complements every t_ij. The normalized sign product on cycle 0,i,j,k,0 reads t_ij+t_jk, not the indicator that the four-cycle is directed.

Let m=n-1 and M=binom(m,2). These rooted signed tests are exactly the edges of the line graph of K_m on its M triangle coordinates. For n>=4:

- A spanning tree of tests recovers the switching class up to full reversal in M-1 readings. Fewer binary tests cannot recover 2^(M-1) classes.
- The full bank uses M(m-2) readings and has binary Hamming distance exactly 2(m-2)=2(n-3). It recovers after any s erasures and t wrong bits when s+2t<2(n-3), and that condition is sharp for arbitrary errors/erasures.
- For distance two, exactly M distinct readings suffice. An Euler tour of K_m, for odd m, orders its edges in a Hamilton cycle in the line graph. For even m, use the tour of K_m minus a perfect matching and insert each omitted edge at a visit to one chosen endpoint. Choose a different endpoint vertex for each insertion; the slots are distinct. The lower bound is minimum degree two in the test graph.

Distance proof: two triangle strings differ on a set U (modulo complement), and the differing reports are its cut. The line graph has degree 2(m-2). Its Laplacian gap is m, since the unsigned incidence matrix B of K_m satisfies BB^T=(m-2)I+J and B^T B = 2I+A(line graph). For 4<=|U|<=M/2 the cut is at least m|U|(1-|U|/M)>=2m. For |U|=1,2,3 use 2(m-2)|U|-|U|(|U|-1), taking the smaller cut side. For m=3 the graph is K3. A singleton achieves distance, and no other smaller side does.

Thus the orbit means of odd motifs (and Hamilton paths) hide every switching class, whereas signed data on individual rooted four-cycles recover the entire class, with a sharp error margin. These are different kinds of observables.

## Replay

The code checks the switching triangle moments on every labeled tournament through order six and all distinct rooted sensor cuts through order eight.

```js
function distance(m) {
  const E = [];
  for (let i=0; i<m; ++i) for (let j=i+1; j<m; ++j) E.push([i,j]);
  const links = [];
  for (let a=0; a<E.length; ++a) for (let b=a+1; b<E.length; ++b)
    if (E[a].some(x=>E[b].includes(x))) links.push([a,b]);
  let d=Infinity, count=0;
  for(let s=1; s<2**(E.length-1); ++s){
    let w=0;
    for(const [a,b] of links) w+=((s>>a)^(s>>b))&1;
    if(w<d){d=w;count=1;}else if(w===d) count++;
  }
  if(d!==2*(m-2)) throw Error([m,d]);
  return [m,E.length,links.length,d,count];
}
function switchMoment(n,mask){
  const S=Array.from({length:n},()=>Array(n).fill(0));let k=0;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){S[i][j]=(mask>>k++&1)?1:-1;S[j][i]=-S[i][j];}
  let sum=0, sq=0, predicted=0;
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++)
    predicted+=S[i].reduce((s,x,k)=>s+x*S[k][j],0)**2/16;
  for(let b=0;b<2**(n-1);b++){
    const a=(i,j)=>S[i][j]*(1-2*(((b>>i)^(b>>j))&1));
    let val=0;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
      if(a(i,j)===a(j,k)&&a(j,k)===a(k,i))val++;
    sum+=val;sq+=val*val;
  }
  const N=2**(n-1);
  if(24*sum!==N*n*(n-1)*(n-2)||sq/N-(sum/N)**2!==predicted)throw Error([n,mask]);
}
for(let n=3;n<=6;n++)for(let t=0;t<2**(n*(n-1)/2);t++)switchMoment(n,t);
console.log([3,4,5,6,7].map(distance));
```
