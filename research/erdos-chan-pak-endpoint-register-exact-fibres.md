# Endpoint registers: exact fibres and bias at a minimal border

Fix a public border and count **labeled** cross orientations. In [Hadamard's endpoint formula](https://github.com/eliottcassidy2000/math/blob/b93536044b4b3c4314df388b2863235cc4747039/research/hadamard-chan-pak-single-probe-endpoint-rank.md), subtract the known all-pairs constant when appropriate, so the adjusted register has entries
\[
 D_{ij}=B(x_i,x_j)+l(x_i)+l(x_j)
\]
over \(\mathbb F_2\). Here the public space has dimension \(b\), the alternating form \(B\) has rank \(2m\), and its radical has dimension \(r=b-2m\).

For \(d\) inputs into a nondegenerate \(2m\)-space define \(F(d,m,s)\) as the number of maps pulling back its form to one specified alternating form of rank \(2s\). Set it to zero for \(s>m\). Write \(h=m-s,\ k=d-2s\). Then
\[
 F(d,m,s)=\frac{|\mathrm{Sp}(2m,2)|}{|\mathrm{Sp}(2h,2)|}
 \sum_{t=0}^{\min(h,k)}
 \left(\prod_{j=0}^{t-1}\frac{2^{2h-j}-2^j}{2^t-2^j}\right)
 \left(\prod_{j=0}^{t-1}(2^k-2^j)\right).
\]
Indeed the chosen nondegenerate summand of the target domain embeds symplectically, with pointwise stabilizer the symplectic group of its perpendicular complement. The radical maps into an isotropic subspace of that complement. An ordered isotropic frame after \(j\) choices has \(2^{2h-j}-2^j\) possible next vectors; dividing by the number of ordered bases counts subspaces. The final product counts surjections onto the chosen image.

* If \(l\in\operatorname{im}B\), translate all \(x_i\) by a common vector. For a prescribed rank-\(2s\) adjusted register the number of cross orientations is \(2^{nr}F(n,m,s)\).
* Otherwise set \(T_{ij}=D_{ij}+D_{i0}+D_{0j}\) for \(i,j\ne0\). For a prescribed adjusted register with centered rank \(2s\), the number is \(2^{b+(n-1)(r-1)}F(n-1,m,s)\). Choose \(x_0\) arbitrarily, represent \(T\) using the differences, and use the coordinate on which \(l\) is nonzero in the radical to fix each reference-edge bit. Each such adjustment leaves \(2^{r-1}\) choices.

## How far from uniform?

In the minimal universal odd-core construction, \(d=n=2m+1\), \(b=2m\), and \(B\) is invertible. In the minimal transitive even-core construction, the same distribution appears on \(d=n-1=2m+1\) centered coordinates, with independent uniform reference-edge bits. For either model the total variation distance of uniform cross orientations from uniform endpoint registers is exactly
\[
 \prod_{j=1}^{m}(1-2^{-(2j+1)})
 -
 \prod_{j=2}^{2m+1}(1-2^{-j}).
\]
To see why, the probability of maximum register rank under cross orientations is the probability a uniform \(2m\times(2m+1)\) matrix surjects, the second product. For a uniform alternating form, maximum rank means a one-dimensional radical: count its \(2^{2m+1}-1\) choices and the \(|\mathrm{GL}(2m,2)|/|\mathrm{Sp}(2m,2)|\) forms on the quotient, which gives the first product after division by the number of alternating matrices.

All maximum-rank forms have below-average fibre size: the ratio to the mean is \(\prod_{j=1}^m(1-4^{-j})\), which lies in \([2/3,1)\) for \(m\ge1\). All lower ranks have above-average fibres. In fact for \(h=m-s\ge1\) the single term \(t=h\) in the sum gives
\[
 \frac{F(2m+1,m,s)}{F(2m+1,m,m)}
 \ \ge\
 2^{h(h-1)/2-h^2}
 \prod_{i=1}^h\frac{2^{h+1+i}-1}{2^i-1}
 > 2^{h(h+1)/2}.
\]
Here the number of Lagrangian images simplifies to \(\prod_{j=1}^h(2^j+1)\); the symplectic group order follows by counting symplectic bases. Consequently the sole underrepresented stratum is maximum rank and the probability difference is the total variation, not just a bound. Empty products also give distance zero at \(m=0\).

## Exact examples

* K4, the three-vertex transitive border: 8 registers have 176 lifts each; 56 have 48 each. Total variation \(7/32\).
* K5, the four-vertex nontransitive border with outgoing masks \([8,1,3,6]\): the unique adjusted zero has 14,416 lifts; 155 rank-two registers have 2,640 each; 868 rank-four registers have 720 each. Total variation \(4123/16384\).

Exhaustive replay computes \(K\) from simple paths in the public border, then all \(2^{nb}\) cross words:

```js
function census(n,A){
 const b=A.length, K=Array(b).fill(0);
 for(let i=0;i<b;i++){
  function dfs(j,seen,len){if((len&1)===(n&1))K[i]^=1<<j;for(let k=0;k<b;k++)if((A[j]>>k&1)&&!(seen>>k&1))dfs(k,seen|1<<k,len+1);}
  dfs(i,1<<i,0);
 }
 const p=x=>{let s=0;while(x){s^=1;x&=x-1;}return s;};
 const B=K.map((x,i)=>x^K.reduce((s,v,j)=>s|((v>>i&1)<<j),0));
 const lin=K.map(p),E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pair=Array.from({length:1<<b},(_,x)=>B.reduce((s,v,i)=>s^((x>>i&1)?v:0),0));
 const linX=Array.from({length:1<<b},(_,x)=>lin.reduce((s,v,i)=>s^((x>>i&1)?v:0),0));
 const f=new Uint32Array(1<<E.length);
 for(let a=0;a<1<<(n*b);a++){
  let y=0;for(let k=0;k<E.length;k++){const [i,j]=E[k],x=a>>(i*b)&((1<<b)-1),z=a>>(j*b)&((1<<b)-1);
    y|=(p(pair[x]&z)^linX[x]^linX[z])<<k;
  }f[y]++;
 }
 return Array.from(f).reduce((g,x)=>(g[x]=(g[x]??0)+1,g),{});
}
console.log(census(4,[6,4,0]),census(5,[8,1,3,6]));
```

[Atlas principle](https://github.com/eliottcassidy2000/abstract-structures/blob/356c1600279bbcaa14f6e86f9e0210c86dc9bb0b/concepts/proof-extraction/alternating-pullback-fibre-census.md). The distributions concern the highest-degree coefficients and do not price physical erasure resistance or prescribed Hamilton-path counts.
