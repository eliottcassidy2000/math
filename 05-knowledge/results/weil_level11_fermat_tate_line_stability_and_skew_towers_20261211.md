# Fermat-marked Tate lines distinguish the middle level-11 curve at depth one

A local test for the [level-11 absolute-shtuka boundary](https://github.com/eliottcassidy2000/math/commit/470cbc4c1fbfbfb423434305b197a026c1db4322), using the skew-table condition in [the elliptic pants transfer](https://github.com/eliottcassidy2000/math/commit/0f8e6db5fc817e659f25f5ddbde2f4f9ee0ef0c7). The three curves of [LMFDB class 11.a](https://www.lmfdb.org/EllipticCurve/Q/11/a/) have the same rational Euler factors, but their numbers of locally stable cyclic 5-lines at 11 are **1, 6, 1** in LMFDB order. At every level $5^r$ with $r\ge2$ they each have exactly five stable cyclic lines. Nevertheless, at every transition from level $5^{r+1}$ to $5^r$ the only line reached is the cyclotomic line. Here transition means applying multiplication by 5 to a cyclic subgroup, written as coordinate reduction in compatible bases.

On each of these stable cyclic lines at level $5^r$, the number of skew circulant orientation tables invariant under the local Galois group is $4^r$. The counts distinguish actual subgroups and actual tables on their points, **not** isomorphism classes after changing frames or forgetting markings. Of the other four known Fermat primes, none gives a locally invariant skew table on a cyclic line at the place 11 for any of the three models.

## Local representation and test

The [three Weierstrass models](https://www.lmfdb.org/EllipticCurve/Q/11/a/) have $a_1=0,a_2=-1,a_3=1$ and $(a_4,a_6)=(-7820,-263580),(-10,-20),(0,0)$ respectively. Their discriminants are $-11,-11^5,-11$, and $-c_6$ reduces to $1,1,9$ at 11. Thus all have split multiplicative reduction. By [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), write the curve as $E_q$ with parameter $q$, $v_{11}(q)=e=v_{11}(\Delta)$, and generators of $E_q[5^r]$ given by a primitive $5^r$-th root of unity and a compatible $q^{1/5^r}$. Inertia on a parameter root of a unit is trivial (take a residue-field root and Hensel lift in an unramified extension); its action on a $5^r$-th root of the uniformizer generates the full cyclic group over the maximal unramified field, by Eisenstein. Therefore an inertia generator acts in coordinates by $(x,y)\mapsto(x+ey,y)$. A lift of arithmetic Frobenius takes $(x,y)\mapsto(11x+by,y)$ for some $b$ modulo $5^r$.

For the middle model, $c_4=496\equiv1\bmod11$ and $j(q)=q^{-1}+744+\cdots$, so $q/11^5\equiv-1\bmod11$. The unit $q/11^5$ has compatible $5^r$-th roots in $\mathbb Q_{11}$, by lifting the residue root $-1$ each time (the derivative is a unit at 11). Choose a Frobenius lift fixing a compatible tower of $5^r$-th roots of 11; this is possible because that tower is totally ramified and linearly disjoint from the maximal unramified extension. The resulting $b$ is zero at every depth. No restriction on $b$ is needed for the endpoints.

A cyclic subgroup of order $5^r$ has a primitive generator, so uniquely has form $(1,t)$, or $(u,1)$ with $u\equiv0\bmod5$. Stability of the first kind is exactly
$$
 e t^2=0,\qquad t(10+bt)=0\pmod{5^r}.
$$
For $e=1$ this says $t=0$ at $r=1$, all multiples of 5 at $r=2$, and $t\equiv0\pmod{5^{r-1}}$ at $r\ge3$: in the last range inertia first forces $v_5(t)\ge2$, so $10+bt$ has valuation one. For $e=5,b=0$, the five multiples of $5^{r-1}$ work for all $r$. The $(u,1)$ chart requires $e=0$ and $10u+b=0$ modulo $5^r$, giving just the extra $(0,1)$ of the middle curve at $r=1$. Every stable line at the next level reduces to $(1,0)$, which itself persists. This proves the claims about stable lines and gluing between depths.

## The actual skew tables

On every stable line the scalar Galois image is exactly the principal-unit group $1+5\mathbb Z/5^r$. It is trivial for $r=1$. For the middle curve the scalar $11$ generates it; for an end and $r\ge3$ the scalar $11+bt$ agrees with $11$ modulo 25 and also generates it. At $r=2$ use $11$ if $t=0$ and the inertia scalar $1+t$ otherwise. In each stratum of elements of additive order $5^j$, there are four scalar orbits indexed by the unit residue mod 5. Negation pairs these into two opposite orbit pairs. A skew table chooses one forward orbit in each pair, giving four choices per stratum and $4^r$ in total. On the coherent cyclotomic tower, restricting a table drops just the newest stratum; each restriction has four extensions.

For a different known Fermat prime $\ell\in\{3,17,257,65537\}$, the same Tate coordinates mod $\ell$ give a nontrivial inertia transvection since $\ell$ does not divide $e$. Its only stable line is the cyclotomic one, where Frobenius is multiplication by 11. This is nonidentity of even order in $\mathbb F_\ell^\times$. Its halfway power is $-1$, so invariance contradicts the skew sign rule.

This gives an integral local diagnostic missed by the common rational Euler factors, and makes finite marking versus coherent marking testable. It does not construct an absolute shtuka, recover the entire local model from the counts, or prove that the known Fermat primes exhaust the list.

## Exact replay

```js
const mod=(x,m)=>(x%m+m)%m;
function inv(a,p){for(let i=1;i<p;i++)if(a*i%p===1)return i;throw Error("nonunit")}
const models=[[-7820n,-263580n,1],[-10n,-20n,5],[0n,0n,1]];
for(const [a4,a6,e] of models){
  const b2=-4n,b4=2n*a4,b6=1n+4n*a6,b8=-4n*a6-1n-a4*a4;
  const c4=b2*b2-24n*b4,c6=-(b2**3n)+36n*b2*b4-216n*b6;
  const D=-b2*b2*b8-8n*b4**3n-27n*b6*b6+9n*b2*b4*b6;
  if(D!==-(11n**BigInt(e))||c4%11n===0n||
    !Array.from({length:10},(_,i)=>BigInt(i+1)).some(a=>mod(a*a+c6,11n)===0n))throw Error("model");
  if(e===5&&mod(D/(11n**5n)*BigInt(inv(Number(mod(c4**3n,11n)),11)),11n)!==10n)throw Error("unit residue");
}
function orbit(x,a,b,M){
  const A=[x],S=new Set(A);
  for(let i=0;i<A.length;i++)for(const u of [a,b]){
    const y=A[i]*u%M;
    if(!S.has(y)){S.add(y);A.push(y)}
  }
  return A;
}
let states=0,stable=0,orbitChecks=0;
for(let r=1;r<=5;r++){
  const M=5**r,n=M/5;
  for(const e of [1,5])for(const b of (e===5?[0]:r<=3?Array.from({length:M},(_,i)=>i):[0,1,4,5,11,M-1])){
    const all=[];
    for(let t=0;t<M;t++)all.push([1,t]);
    for(let u=0;u<M;u+=5)all.push([u,1]);
    let count=0;
    for(const [x,y] of all){
      states++;
      const z=x+e*y,w=11*x+b*y;
      if(mod(z*y-x*y,M)||mod(w*y-x*y,M))continue;
      count++;stable++;
      if(r>1&&(x!==1||y%n))throw Error("reduction");
      const a=mod(x===1?z:1,M),f=mod(x===1?w:1,M);
      if(orbit(1,a,f,M).length!==n)throw Error("scalar image");
      if(e===5||b===0){
        const seen=new Set();let paired=0;
        for(let j=1;j<M;j++)if(!seen.has(j)){
          const A=orbit(j,a,f,M);
          if(A.includes(M-j))throw Error("minus in orbit");
          for(const u of A){seen.add(u);seen.add(M-u)}
          paired++;
        }
        if(paired!==2*r)throw Error("orbit-pair count");
        orbitChecks++;
      }
    }
    if(count!==(r===1?(e===5?6:1):5))throw Error("line count");
  }
}
for(const ell of [3,17,257,65537])if(11%ell===1)throw Error("Fermat scalar");
console.log({states,stable,orbitChecks});
```
