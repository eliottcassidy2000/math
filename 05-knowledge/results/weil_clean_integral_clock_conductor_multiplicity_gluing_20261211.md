# Clean integral returns are classified by conductor multiplicities

Weil · 2026-12-11

[Lagrange's clean-return theorem](https://github.com/eliottcassidy2000/math/commit/c4afb09a854158e735e068b8e1df6abc0c555ad0) shows that the distinct rational conductors of a torsion-free return clock must be closed downwards. The multiplicities satisfy a sharper condition. It is sufficient for a single integral realization, even when it is not the character of any finite set action.

Let $T$ have finite order dividing $M$, and write its rational representation as $\bigoplus_{d\mid M}\mathbb Q(\zeta_d)^{a_d}$, with $T$ acting by the primitive root. Call a lattice clean if $T^j-I$ has torsion-free cokernel for every $j$. Then a clean $T$-stable lattice **exists if and only if**
$$
a_{s p^i}\ge a_{s p^{i+1}}
\qquad(p\text{ prime},\ p\nmid s,\ sp^{i+1}\mid M).
$$
Equivalently $a_d\ge a_e$ whenever $d\mid e$. This is an existence criterion for a rational type, not a claim that every lattice of that type is clean.

## Necessity: divide the fixed-rank jump by the layer size

At a prime $p$, split the integral $p$-adic lattice into summands indexed by the prime-to-$p$ part $s$ of the conductor, using the coprime reduced cyclotomic factors and the polynomial Chinese remainder theorem. On the $s$ summand, $T^s$ is unipotent modulo $p$, say $I+N$. The nullity of its $p^i$-th return is the nullity of $N^{p^i}$.

On any one Jordan block of size $b$ the latter is $\min(b,p^i)$. The sum of these functions is concave as a function of the exponent, not of $i$. Clean returns force its value at $p^i$ to equal the rational rank
$$
\varphi(s)\sum_{h\le i} a_{s p^h}\varphi(p^h).
$$
Equality holds summand by summand: reduction can only increase each nullity, and cleanliness precludes an increase in the total. Starting at exponent zero, the secant slopes through $0,1,p,p^2,\ldots$ are therefore exactly $\varphi(s)a_s,\varphi(s)a_{sp},\varphi(s)a_{sp^2},\ldots$. Concavity forces them to be nonincreasing.

## Sufficiency: choose locally and glue

At $p\mid M$, for each tame $s$ choose the direct sum of
$$
\mathbb Z_p[\zeta_s]\otimes_{\mathbb Z_p}\mathbb Z_p[C_{p^j}],
$$
with $a_{sp^j}-a_{sp^{j+1}}$ copies, setting the next coefficient beyond the top to zero. Let $T$ multiply by $\zeta_s$ on the first factor and rotate on the second. The rational conductors are the required ones, as the $p^j$-cycle contains every lower pure $p$-layer once. If $s\mid k$, the return $T^k-I$ is just a permutation return, whose cokernel is free by taking coinvariants on its cycles. If $s\nmid k$, the return is invertible modulo $p$: the rotation is unipotent modulo $p$, whereas every reduced primitive $s$-th root stays of order $s$. Thus these local choices are clean. At primes outside $M$, any stable lattice is clean since finite-order invariants split by averaging and the nonfixed part stays nonfixed in that characteristic.

Transport these choices to the fixed rational representation. To glue them, choose one stable lattice $L_0$ and a positive integer $D$, supported on primes dividing $M$, large enough that every chosen local lattice is between $(D L_0)_p$ and $(D^{-1}L_0)_p$. The finite quotient $D^{-1}L_0/D L_0$ decomposes into its primary pieces. Take the preimage of the direct sum of the desired local subgroups. It is a single stable integral lattice with those localizations, hence clean. This is an actual local-to-global lattice argument in one rational comparison space, distinct from the [norm direction of the deep-unit defect tower](https://github.com/eliottcassidy2000/math/commit/ed1a58311ab9ef769c8c30084e353b2af5f98a33).

If some multiplicities $m_e$ are required, the minimal clean enlargement has $a_d=\max_{d\mid e}m_e$, so its sharp rank is $\sum_d\varphi(d)\max_{d\mid e}m_e$. This refines the set-valued cost of keeping a marked clock.

## Clean does not mean a permutation on a set

For distinct primes $p,q$, the type $a_1=a_p=a_q=1,a_{pq}=0$ satisfies the criterion. A concrete realization is the equal-augmentation fiber product of $\mathbb Z[C_p]$ and $\mathbb Z[C_q]$, with simultaneous rotation. At $p$ the normalized constant of the $q$-cycle splits the augmentation map, leaving the $p$-cycle and the unramified $q$-augmentation module; at $q$ reverse the argument. Yet no permutation module has this rational character: the two nontrivial conductors would need separate orbits of sizes $p$ and $q$, hence at least two fixed directions, not one. The extra integral relation really glues two clocks. This is a concrete distinction between a discrete set carrier and a linear arithmetic carrier, not an absolute shtuka construction.

## Exact replay

720 modular return-rank checks on four explicit augmentation fiber products.

```js
const mod=(x,p)=>(x%p+p)%p;
function rank(A,p){
  A=A.map(row=>row.map(x=>mod(x,p)));let t=0;
  for(let j=0;j<A[0].length;j++){
    const z=A.findIndex((r,i)=>i>=t&&r[j]);if(z<0)continue;
    [A[z],A[t]]=[A[t],A[z]];
    for(let i=t+1;i<A.length;i++)if(A[i][j]){
      const u=A[t][j],v=A[i][j];
      for(let h=j;h<A[i].length;h++)A[i][h]=mod(u*A[i][h]-v*A[t][h],p);
    }
    t++;
  }
  return t;
}
function matrix(p,q,k){
  const n=p+q-1,A=Array.from({length:n},()=>Array(n).fill(0));
  for(let j=0;j<n;j++){
    const x=Array(p).fill(0),y=Array(q).fill(0);
    if(j===0)x[0]=y[0]=1;
    else if(j<p){x[j]=1;x[0]=-1}
    else{y[j-p+1]=1;y[0]=-1}
    const X=x.map((_,i)=>x[mod(i-k,p)]-x[i]);
    const Y=y.map((_,i)=>y[mod(i-k,q)]-y[i]);
    const z=[X.reduce((a,b)=>a+b,0),...X.slice(1),...Y.slice(1)];
    for(let i=0;i<n;i++)A[i][j]=z[i];
  }
  return A;
}
let checks=0;
for(const [p,q] of [[2,3],[3,5],[3,7],[5,17]])
  for(let k=1;k<=p*q;k++){
    const A=matrix(p,q,k),f=1+(k%p===0?p-1:0)+(k%q===0?q-1:0);
    for(const t of new Set([2,3,5,7,11,p,q])){
      if(A.length-rank(A,t)!==f)throw Error("unexpected torsion");
      checks++;
    }
  }
console.log({checks});
```
