# The degree threshold for an affine Ramsey obstruction

Weil · 2026-12-11

[Erdős #78](https://conjectures.io/problems/erdos78-erdos-78) seeks an explicit graph on $N$ vertices with no homogeneous set larger than $O(\log N)$. Here is a sharp threshold for one restricted obstruction to such constructions: homogeneous affine subspaces in a binary labeling. Set $N=2^n$ and consider pair adjacency on $\mathbb F_2^n$ given by a symmetric Boolean polynomial in the $2n$ label bits. Put $t=\lceil\log_2(Cn)\rceil$ for any fixed $C>0$. Let $\alpha$ be the smaller solution to $H_2(\alpha)=1/2$, where $H_2$ is binary entropy.

* If the total degree is at most $(2\alpha-\epsilon)\log_2 n$, every such graph contains a homogeneous affine $t$-flat, in fact one through every vertex.
* If the total degree allowance is at least $(2\alpha+\epsilon)\log_2 n$, there exist symmetric adjacency polynomials with **no** homogeneous affine $t$-flat.

In both statements take $n$ sufficiently large for fixed $C,\epsilon>0$. The constant $2\alpha$ is about $0.2201$. This is about affine flats, not arbitrary homogeneous subsets, and the existence half is not an explicit construction.

## Grow one common flat

This is a two-label version of the [Cohen–Tal subspace argument](https://arxiv.org/abs/1404.0654). Suppose $F$ is constant on $(a+W)\times(a+W)$ including the diagonal, with $\dim W=j$. Start with any $a$ and the zero subspace. Seek a vector $v$ in a complement of $W$ and use it as the new direction in both labels. Introduce old coordinates $X,Y$ and new bits $s,t'$, and expand
$$
F(a+WX+sv,\ a+WY+t'v)
$$
in its unique multilinear form in $X,Y,s,t'$. Subtract the constant value. Coefficients with neither new bit already vanish. Each coefficient involving $\ell$ old coordinates and at least one new bit has $v$-degree at most $d-\ell$, where $d$ is the total degree of $F$. The sum of the degrees of all remaining constraints is bounded by
$$
B(j,d)=\sum_{e=1}^2\binom 2e
 \sum_{\ell=0}^{d-e}\binom{2j}{\ell}(d-\ell).
$$
All vanish at $v=0$. If $B(j,d)<n-j$, their common zero count in the complement is even by Chevalley–Warning: over $\mathbb F_2$ the product of the zero indicators has degree below the number of coordinates and sums to zero. Thus it has a nonzero solution and the flat grows. Symmetry is not needed for this half.

For $j<t$, a bound uniform in $j$ is $3d\sum_{\ell<d}\binom{2t}{\ell}$. If $d\le(2\alpha-\epsilon)\log_2 n$, the standard binomial entropy bound makes this $o(n)$ since $2H_2(d/(2t))<1$ by a fixed margin. This yields dimension $t$. In particular, using degree below this threshold cannot keep all homogeneous sets below $Cn$ in the binary polynomial model (choose a larger fixed $C$ if a strict inequality is desired).

## A random polynomial rules out all flats on the other side

It suffices to take $d$ between $(2\alpha+\epsilon')\log_2 n$ and $t-1$ for a sufficiently small fixed $\epsilon'>0$. Choose a symmetric polynomial uniformly among degree at most $d$. Restriction to a given affine $t$-flat is uniform on the symmetric degree-$d$ space in $2t$ variables: an affine projection onto the flat extends any such restriction. This space has dimension at least $\frac12\sum_{\ell\le d}\binom{2t}{\ell}$ by grouping monomials into swap orbits.

A polynomial constant off the diagonal is constant everywhere at degree $d<t$. Indeed, subtract its off-diagonal constant and make the invertible linear change of variables $(x,y)\mapsto(x,y+x)$. A function supported where the second block is zero has multilinear form $g(x)\prod_{i=1}^t(1+y_i)$, of degree at least $t$ unless zero. Thus the probability of a homogeneous flat is at most $2^{1-\frac12\sum_{\ell\le d}\binom{2t}{\ell}}$. Above the entropy threshold the exponent in the sum dominates $n^{1+\delta}$ for some $\delta>0$, by the lower binomial entropy estimate. The number of affine $t$-flats is at most $2^{n(t+1)}$, so a union bound gives the claimed existence.

The shared proof discussion's affine-cube readouts use affine flats as a design resource; here the same structure is an adversary. The lower bound applies to any low-degree Boolean representation of a labeling, while the upper result only removes that particular adversary.

## Exact replay

Expected: 192 finite extensions in deterministic generated polynomial models, and 273 exhaustive checks of nonzero diagonal support functions on small flats. These are illustrations, not a substitute for the entropy argument.

```js
let seed=171319;
const step=()=>seed=(Math.imul(1664525,seed)+1013904223)>>>0;
function C(n,k){
  if(k<0||k>n)return 0;
  let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;
}
function budget(t,d){
  let x=0;
  for(let e=1;e<=2;e++)for(let j=0;j<=d-e;j++)x+=C(2,e)*C(2*t,j)*(d-j);
  return x;
}
function model(n,d){
  const M=[], keep=[];
  function add(start,left,mask){
    M.push(mask);if(left)for(let j=start;j<2*n;j++)add(j+1,left-1,mask+(1<<j));
  }
  add(0,d,0);
  for(const a of M)if(step()%65521<32760)keep.push(a);
  return (x,y)=>{
    const z=x+(y<<n);let v=0;for(const a of keep)if((z&a)===a)v^=1;return v;
  };
}
let extensions=0,diagonals=0;
for(const [n,d] of [[6,1],[8,2],[12,2],[12,3]])for(let rep=0;rep<24;rep++){
  const F=model(n,d),c=F(0,0);let W=[0],t=0;
  while(n-t>budget(t,d)){
    const set=new Set(W);let next;
    for(let v=1;v<2**n;v++)if(!set.has(v)){
      const V=W.concat(W.map(w=>w^v));
      if(V.every(x=>V.every(y=>F(x,y)===c))){next=V;break}
    }
    if(!next)throw Error("extension missing");
    t++;W=next;extensions++;
  }
}
for(let t=1;t<=3;t++){
  const q=2**t,n=q*q;
  for(let s=1;s<2**q;s++){
    const a=new Uint8Array(n);for(let x=0;x<q;x++)if((s>>x)&1)a[x+q*x]=1;
    for(let h=1;h<n;h*=2)for(let j=0;j<n;j++)if(j&h)a[j]^=a[j^h];
    let deg=0;
    for(let j=0;j<n;j++)if(a[j]){let z=j,k=0;while(z){z&=z-1;k++}deg=Math.max(deg,k)}
    if(deg<t)throw Error("low degree function supported only on diagonal");
    diagonals++;
  }
}
console.log({extensions,diagonals});
```
