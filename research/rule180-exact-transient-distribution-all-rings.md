# Exact finite-ring preperiod distribution for Rule 180

The [moving-frame cyclic decomposition](https://github.com/eliottcassidy2000/math/blob/4e1eb188bd338069465179e823ecb0844f1d2c88/research/weil-rule180-cyclic-run-parity-transient.md) and [stationary twisted return formula](https://github.com/eliottcassidy2000/math/blob/bf30160139261348312aca88521f44ee46f08142/research/rule180-twisted-ring-returns-pascal-necklaces.md) give the entire preperiod law. Here preperiod means the least time to enter any cycle of the stationary map, not time to reach the all-one row.

**Theorem.** On odd rings every labeled row already lies on a cycle. For ring length $2m$, put $e=2^{v_2(m)}$. For each $1\le j\le e$, exactly $2^{m-e+j}$ labeled rows have preperiod $j$. No longer preperiod occurs. In particular the number of transient rows is $2(2^m-2^{m-e})$; exactly $2^m$ have the maximal preperiod $e$. A uniformly drawn row conditional on being transient is typically within a bounded number of steps of the *maximum*, not the minimum: for $0\le d<e$,
$$
\Pr(e-j\ge d\mid j>0)=\frac{2^{e-d}-1}{2^e-1}.
$$

**Proof.** Write the stationary map as $F=ST$, with $S$ the cyclic one-site shift and $T$ the moving-frame rule. The maps commute. A point is periodic under $T$ iff it is periodic under $F$: raise a return to the ring length so all spatial shifts disappear. The same equivalence applied to their images, which differ by a shift, gives identical preperiods pointwise. Nonalternating markers give invertible sentinel chains; the all-one row is fixed. The only remaining cases are the two alternating marker sheets, which are possible only on an even ring. Parameterize each by the complemented free bits $y\in\mathbb F_2[X]/(X^m-1)$, with $T$ acting by $1+X$. The zero vector represents the all-one row on both sheets, so count it only once; the sheets have otherwise disjoint rows by marker uniqueness.

Factor $X^m-1=(X+1)^e h(X)$, with $h$ coprime to $X+1$. By CRT, the first summand is nilpotent under $T$ and the second is invertible, of dimension $m-e$. The preperiod is exactly the first time the nilpotent component vanishes. The kernel of $(1+X)^j$ on this first summand has size $2^j$ for $j\le e$, giving exactly $2^{j-1}$ new vectors at step $j$. Multiply by $2^{m-e}$ and two sheets. This proof also applies to odd rings of size one and even rings of size two. The polynomial-ring method is the same as for additive controls in [Martin, Odlyzko and Wolfram](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf); the extra step is locating exactly which nonlinear marker sheets use it.

A power-of-two ring has $h=1$, so every alternating-sheet row does reach all ones, in agreement with the earlier maximum-time result. On general rings the invertible part need not vanish: exactly $2(2^e-1)$ nonconstant rows eventually reach all ones. Thus a count based only on all-one absorption misses most transients when the odd part of $m$ is large. The coarse marker is sufficient to locate the possible transient subsystem, but its phase alone cannot read the depth: that requires the valuation of the named nilpotent component.

## Replay

The following compares the law to the full stationary state graph for lengths 1 through 16 (131,070 labeled states total).

~~~js
const bit=(x,i,n)=>(x>>((i%n+n)%n))&1;
function F(x,n) {
  let y=0;
  for(let j=0;j<n;j++) y|=(bit(x,j-1,n)^(bit(x,j,n)&(1-bit(x,j+1,n))))<<j;
  return y;
}
for(let n=1;n<=16;n++){
  let d=Array(1<<n).fill(-1),count=Array(1+n).fill(0),m=n/2,e=n%2?0:(m&-m);
  for(let x=0;x<1<<n;x++)if(d[x]<0){
    const visited=new Map();
    let y=x;
    while(d[y]<0&&!visited.has(y)){visited.set(y,visited.size);y=F(y,n)}
    if(d[y]>=0){let k=d[y];for(const z of [...visited.keys()].reverse())d[z]=++k}
    else for(const [z,k] of visited)d[z]=Math.max(0,visited.get(y)-k);
  }
  for(const j of d)count[j]++;
  for(let j=1;j<=n;j++)if(count[j]!== (j<=e?2**(m-e+j):0))throw Error([n,j,count[j]]);
}
~~~

This classifies a nonlinear control, not the fixed-seed Rule 30 prize column or the integer Gilbreath boundary.
