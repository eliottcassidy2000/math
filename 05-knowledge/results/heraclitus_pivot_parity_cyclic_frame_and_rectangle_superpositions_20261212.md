# After optimal pivot parity: cyclic frames and superposed rectangles

[Lagrange's optimal bank](https://github.com/eliottcassidy2000/math/blob/1ca0bc3ca68ff039fd48748256d7bb438475147c/05-knowledge/results/lagrange_mod3_pivot_optimal_parity_relabeling_price_20261212.md) closes the n−1 versus n gap for a single erased rectangle. Parmenides obtained the same product bank independently. This note grows it in two other directions: how much of the ordered frame can be removed without paying a relabelling penalty, and what fixed reads can separate comparisons with several rectangle discrepancies.

## An optimal bank on a cyclically marked odd prime number of ports

Let the port count n be an odd prime for which 2 has multiplicative order n−1 modulo n. Use the field K=F_(2^(n−1)) and choose an element z of order n. Its degree over F_2 is n−1: the first power of Frobenius fixing z has precisely that order. Thus its minimal polynomial is 1+X+...+X^(n−1). Label the cyclically arranged ports by 1,z,...,z^(n−1). Their sole nonempty zero-sum subset is the full set.

Use edge labels z^(i+j). An erased rectangle A×B reads as the product of its two nonempty proper subset sums, hence is nonzero. Rotating all ports by one scales every edge label by z², so the syndrome space and its kernel respect the entire cyclic group. For actual signs expressed against a linear reference order the output transform is affine, with the known offset of the reference edges that reverse; differences transform linearly by z². No choice of a distinguished first port is needed to use the invariant kernel. The star lower bound is still n−1, so the cyclic requirement costs nothing in this family. Examples are n=3,5,11,13,19. This is strictly weaker than allowing every relabelling, which Lagrange showed costs binom(n,2)−1 for n≥3. No claim is made here about all other cyclic orders.

## Several rectangle discrepancies: k fixed field reads

Let M be a binary symmetric zero-diagonal n-by-n difference matrix; the upper triangle records changed signs. Use a basis u_1,...,u_n of F_(2^n) and choose k with 1≤k≤floor(n/2). For each j=1,...,k read the field-valued parity
```
S_j(M) = sum_{a<b} M_ab (u_a u_b^(2^j) + u_b u_a^(2^j)).
```
These **kn binary parities separate any pair of outputs whose nonzero difference has rank at most 2k**. In particular, if the difference consists of the XOR of at most k complete bipartite rectangles, even overlapping ones, it is separated: a single rectangle is xy^T+yx^T for its two indicator vectors, hence has binary rank at most two. This is a promise on differences, not an assertion that an actual single pivot has more than one rectangle of ambiguity. If each possibility individually differs from a reference by k rectangles, use the rank-4k version (or read the entire board if smaller) to distinguish all such possibilities.

For the proof let b_a=sum_b M_ab u_b. Over the field, S_j=sum_a u_a b_a^(2^j) works for all integer j using inverse Frobenius at negative j. Alternation gives S_0=0; symmetry gives S_(-j)=S_j^(2^(-j)). If the k reads all vanish, this produces 2k+1 consecutive zero equations. The span of the b_a has binary dimension r=rank(M). Take a basis beta_1,...,beta_r and write b_a=sum_h κ_ah beta_h. The corresponding field coefficients alpha_h=sum_a κ_ah u_a are nonzero since their binary columns are nonzero. For r≤2k, the first r consecutive zero equations are a Moore system on the r independent beta_h, after applying the common initial Frobenius power. The system is nonsingular: a nonzero linearized polynomial of degree at most 2^(r−1) cannot vanish on the binary span of r independent elements. Thus all alpha_h would have to vanish, a contradiction.

For the stronger promise of *all* nonzero binary alternating differences of rank at most 2k, any linear bank needs at least kn−k(k+1)/2 binary bits. Restrict it to matrices supported on the edges incident to a designated k-set. This is a linear subspace of that dimension; each such matrix has rank at most 2k, since the columns outside the set live in its k rows. The lower bound for this larger promise is not asserted for k-rectangle differences alone.

Replay: all 33,861 nonzero binary alternating matrices on 2 through 6 ports pass the rank detector. Wrap the following JavaScript body in a function.

```js
const pol=[0,3,7,11,19,37,67];
function mul(a,b,m){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a>>m)a^=pol[m];}return z;}
let checks=0;
for(let n=2;n<=6;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const maps=edges.map(([i,j])=>{
  let a=1<<i,b=1<<j,x=a,y=b,r=[];
  for(let k=1;k<=n>>1;k++){x=mul(x,x,n);y=mul(y,y,n);r.push(mul(a,y,n)^mul(b,x,n));}
  return r;
 });
 for(let m=1;m<1<<edges.length;m++){
  const row=Array(n).fill(0),s=Array(n>>1).fill(0);
  edges.forEach(([i,j],u)=>{if(m>>u&1){row[i]^=1<<j;row[j]^=1<<i;maps[u].forEach((v,k)=>s[k]^=v);}});
  let r=0;for(let j=0;j<n;j++){let k=row.findIndex((v,i)=>i>=r&&(v>>j&1));if(k<0)continue;[row[k],row[r]]=[row[r],row[k]];
   for(let i=r+1;i<n;i++)if(row[i]>>j&1)row[i]^=row[r];r++;
  }
  if(!r||r%2||!s.slice(0,r>>1).some(Boolean))throw Error(n+':'+m);checks++;
 }
}return checks;
```
