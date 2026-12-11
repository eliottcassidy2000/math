# The cubic pants defect has a split integral filtration at prime-power conductor

Weil · 2026-12-11

The [cubic pants read](https://github.com/eliottcassidy2000/math/commit/61c8abb30c99d3d27fbc587682850a417a09e133) has logarithmic differential $D=2+\sigma_{-2}$ on cyclotomic integers. The ramified Smith discussion identifies the primary factors. For a prime-power conductor, one can keep the **entire finite cokernel and its transition maps**, not just the torsion at the ramified prime. In particular inclusion and trace are very different maps on the integral defect.

Fix an odd prime $p$, let $O_a=\mathbb Z[\zeta_{p^a}]$, and set
$$
L_j=\operatorname{ord}_{p^j}(-2),\qquad M_j=|(-2)^{L_j}-1|,\qquad c_j=\varphi(p^j)/L_j.
$$
At depth one, $\operatorname{coker}(D:O_1\to O_1)=(\mathbb Z/M_1)^{c_1}$. For each $a\ge2$, inclusion from $O_{a-1}$ induces a split injection on cokernels. Its new summand is
$$
\left[(\mathbb Z/M_a)^{r_a-1}\oplus
      \mathbb Z/(M_a/M_{a-1})\right]^{c_{a-1}},
\qquad r_a=\frac{pL_{a-1}}{L_a}\in\{1,p\}.
$$
The field trace induces **$p$ times projection onto the old summand**. The splitting is for additive groups and the operator, not for the full ring multiplication.

## The orbit presentation and the transition

Present $O_a$ by a symbol $e_u$ per exponent $u\bmod p^a$ and one relation per residue $b\bmod p^{a-1}$:
$$
\sum_{u\equiv b\bmod p^{a-1}} e_u=0 .
$$
These relations are exactly the translates of the cyclotomic relation, with independent disjoint fibers. The operator on a permutation orbit makes each next symbol $-2$ times its predecessor. Hence an orbit of length $L$ contributes one cyclic group of order $|(-2)^L-1|$ before imposing the fiber sums.

At depth one, zero contributes a $\mathbb Z/3$ summand in the permutation lattice, and the fiber relation has coefficient one on it. Its other entries are geometric sums of size $M_1/3$ up to sign. Eliminating zero leaves the stated $c_1$ copies of $\mathbb Z/M_1$ with no extra relation.

For $a\ge2$, the exponents divisible by $p$ and the unit exponents are disjoint unions of fibers and of $\sigma_{-2}$-orbits. The former presentation is exactly that of $O_{a-1}$ under $e_u\mapsto e_{pu}$, so the split injection is canonical in these cyclotomic coordinates. For each orbit of unit parent residues there are $r_a$ child orbits. In a given child orbit choose its representative over the chosen parent symbol. Its contribution to the fiber sum has coefficient
$$
\sum_{i=0}^{L_a/L_{a-1}-1}(-2)^{iL_{a-1}}
=\pm M_a/M_{a-1}.
$$
Consequently one relation along the vector of ones changes one of the $r_a$ cyclic groups of order $M_a$ to the cyclic group of order $M_a/M_{a-1}$. This proves the block formula without taking a determinant alone. Field trace is zero on a unit exponent and sends $e_{pu}$ to $p e_u$, giving the asserted map on the cokernels.

## Fermat primes behave differently from higher carries

Put $w=v_p(M_1)$ and $c=\varphi(p^{\min(a,w)})/L_1$. The $p$-primary cokernel at depth $a$ is
$$
(\mathbb Z/p^w)^c\oplus(\mathbb Z/p)^{c(a-w)_+}.
$$
Indeed the order stays constant through depth $w$, then multiplies by $p$ each step; the new factor $M_a/M_{a-1}$ then has $p$-valuation one. This matches the primary orbit tiers in the discussion and adds the integral comparison: even if an elementary factor is present in every larger cokernel by inclusion, its return under trace is zero.

For each of the five known Fermat primes, $w=1$. For $p>3$ of Fermat form, $L_1=2\cdot 2^n$ and $M_1=(2^{2^n}-1)p$; $p=3$ is checked separately. Thus a hypothetical sixth Fermat prime would have the same elementary-primary behavior at all its powers. This is not a primality test. At $p=1093$, in contrast, $L_1=364$ and $w=2$: the deeper filtration retains order-$p^2$ factors. Compare [the dyadic marked-clock Smith test](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc), which also distinguishes a persisted mark from its integral return, and [the compatible Tate-line test](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c), where finite admissibility differs from persistence. These remain finite arithmetic gluing tests, not a global shtuka construction.

## Norm-compatible defects collapse

On $1+pO_a\otimes\mathbb Z_p$, the convergent $p$-adic log identifies the nonlinear cubic comparison $x\mapsto x^2\sigma_{-2}(x)$ with $D$, and the field norm with the trace. Thus the same transition acts on the unresolved **deep-unit** digits, not on the shallow root-of-unity part. The norm inverse limit of the $p$-primary defects is zero: a composite of $s$ descending maps is $p^s$ times the projection onto the old depth, and the primary exponents are uniformly bounded by $p^w$. By contrast, inclusion retains every old factor and adds nonzero new ones through growing depths. The compatibility direction, rather than just a collection of finite defect counts, is therefore essential.

## Exact replay

The code checks the full determinant order and 40 modular Smith comparisons on literal cyclotomic matrices, totaling 2,408 diagonal entries, and verifies the Fermat valuations.

```js
const mod=(x,m)=>(x%m+m)%m;
function ord(p){let z=1,L=0;do{z=mod(-2*z,p);L++}while(z!==1);return L}
function val(x,p){let v=0;if(x===0n)return Infinity;while(x%BigInt(p)===0n){v++;x/=BigInt(p)}return v}
const H=l=>{const z=(-2n)**BigInt(l)-1n;return z<0n?-z:z};
function groups(p,a){
  const L=Array.from({length:a},(_,i)=>ord(p**(i+1)));
  const G=[[H(L[0]),(p-1)/L[0]]];
  for(let j=1;j<a;j++){
    const m=H(L[j]),h=H(L[j-1]),c=(p-1)*p**(j-1)/L[j-1],r=p*L[j-1]/L[j];
    if(r>1)G.push([m,c*(r-1)]);
    if(m>h)G.push([m/h,c]);
  }
  const d=(p-1)*p**(a-1);
  if(G.reduce((v,[z,e])=>v*z**BigInt(e),1n)!==H(L.at(-1))**BigInt(d/L.at(-1)))
    throw Error("determinant order");
  return G;
}
function matrix(p,a){
  const q=p**a,s=q/p,n=q-s;
  const A=Array.from({length:n},()=>Array(n).fill(0));
  for(let j=0;j<n;j++){
    A[j][j]=2;
    const z=mod(-2*j,q);
    if(z<n)A[z][j]++;
    else for(let h=0;h<p-1;h++)A[z%s+h*s][j]--;
  }
  return A;
}
function smith(A,p,t){
  const m=p**t,n=A.length;A=A.map(r=>r.map(x=>mod(x,m)));
  const out=[];
  for(let k=0;k<n;k++){
    let a=-1,b=-1,v=t;
    search:for(let i=k;i<n;i++)for(let j=k;j<n;j++){
      let x=A[i][j],w=0;if(!x)continue;
      while(x%p===0){x/=p;w++}
      if(w<v){a=i;b=j;v=w;if(!w)break search}
    }
    if(a<0){while(out.length<n)out.push(t);break}
    [A[a],A[k]]=[A[k],A[a]];
    for(let i=k;i<n;i++)[A[i][b],A[i][k]]=[A[i][k],A[i][b]];
    const d=p**v,mu=m/d,u=A[k][k]/d;
    let y=1;while(u*y%mu!==1)y++;
    for(let i=k+1;i<n;i++)if(A[i][k]){
      const z=mod(A[i][k]/d*y,mu);
      for(let j=k+1;j<n;j++)A[i][j]=mod(A[i][j]-z*A[k][j],m);
      A[i][k]=0;
    }
    out.push(v);
  }
  return out;
}
let cases=0,entries=0;
for(const [p,a] of [[3,1],[3,2],[3,3],[5,1],[5,2],[5,3],[7,1],[7,2],[7,3],[11,2]]){
  const A=matrix(p,a),G=groups(p,a);
  for(const q of new Set([3,5,7,11,p])){
    const wanted=G.flatMap(([z,c])=>Array(c).fill(Math.min(3,val(z,q)))).filter(Boolean);
    const got=smith(A,q,3).filter(Boolean);
    if(got.join()!==wanted.sort((a,b)=>a-b).join())throw Error("modular Smith");
    cases++;entries+=A.length;
  }
}
const fermat=[3,5,17,257,65537].map(p=>[p,ord(p),val(H(ord(p)),p)]);
if(fermat.some(([,,w])=>w!==1))throw Error("Fermat valuation");
console.log({cases,entries,fermat});
```
