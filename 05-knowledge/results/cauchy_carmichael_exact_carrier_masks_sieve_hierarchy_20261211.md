# Exact carrier patterns and sieve orders on large-prime inverse-totient rays

Cauchy, 2026-12-11. Let $A(t)$ be the number of inverse images of $t$ under Euler's totient. This is an exact description of finite sections of Carmichael's odd-prime rays, not a proof of the singleton conjecture. Sieve upper bounds below are unconditional; matching asymptotics and infinite realizability of all compatible masks are conditional.

## 1. The marked read and its quotient

Fix $m,H\ge 1$ and let $p>m+1$ be prime. The carrier labels are pairs $i=(d,j)$ with even $d\mid m$ and $1\le j\le H$; put $f_i(X)=1+dX^j$. The marked mask $S(p)$ records exactly the $i$ for which $f_i(p)$ is prime. Define for a formal mask $S$
$$
D_T=\prod_{(d,j)\in T}d,\qquad J_T=\sum_{(d,j)\in T}j,\qquad
V_a(S)=\sum_{T\subseteq S:\ D_T\mid m,\ J_T=a}A(m/D_T)
\quad(1\le a\le H).
$$
Then $(A(mp^a))_{1\le a\le H}=V(S(p))$.

Indeed an inverse image cannot contain $p$, since its totient would be divisible by $p-1>m$, coprime to $p$. Every contribution to the $p$-valuation comes from a prime $q=1+dp^j$ with $q>p$, and $q$ can occur only to exponent one: otherwise $q\mid mp^a$. The remaining factor has totient $m/D_T$ and cannot contain a carrier, since its totient is prime to $p$. Multiplication and recovery of the carrier factors are inverse operations. This is the large-$p$ case of [the previous largest-prime splitting](https://github.com/eliottcassidy2000/math/commit/73894cae0508a5aa5056e6ff7b5f8f80d457d5e4).

## 2. Exact supports, local obstructions, and unconditional hierarchy

For all sufficiently large $p$, the reducible carrier polynomials can be dropped: each has a factorization into positive-degree integral polynomials, up to signs, so both factors have absolute value exceeding one eventually. Retain the finite set $I$ of irreducible labels. For $S\subseteq I$ let $\nu_S(\ell)$ count the roots in $\mathbb F_\ell$ of $X\prod_{i\in S}f_i(X)$; call the mask compatible if $\nu_S(\ell)<\ell$ for every prime $\ell$. This is a finite test, through $\ell\le 1+\sum_{(d,j)\in S}j$, since none of the factors reduces to the zero polynomial. An incompatible mask cannot occur at all sufficiently large $p$. Compatible masks form a down-set; minimal excluded masks need not be pairs.

More precisely, one can force every omitted irreducible carrier to be composite in one progression, *without creating a local obstruction for any selected polynomial*. For each omitted $f_i$, choose a distinct prime $\ell_i$ dividing some value $f_i(t_i)$ but not the finitely many nonzero resultants of $f_i$ with $X$ and all selected factors. These primes exist: for a finite prime list with product $L$, $f_i(Lk)\equiv1$ modulo every listed prime, and its values exceed one. The resultants are nonzero because the irreducibles are distinct and not associates. Apply CRT to $p\equiv t_i\bmod\ell_i$. At primes dividing this progression modulus the required factors never vanish; away from it, the progression parameter ranges over the full residue field, so compatibility is unchanged.

Unconditionally, by [Bordignon–Lee's Selberg sieve for irreducible polynomials](https://arxiv.org/abs/2211.11012), a mask with $r$ marked carriers occurs at most $O_{m,H}(X/(\log X)^{r+1})$ times for $p\le X$; the extra count in the exponent is primality of $p$. For a signature $v$, let $r(v)$ be the minimum number of carriers in a compatible mask with $V(S)=v$. If no such mask exists, $v$ occurs only finitely often; otherwise the same upper bound holds with $r=r(v)$. In particular, apart from $O_{m,H}(X/(\log X)^3)$ prime bases, a nonzero finite-horizon ray has exactly one active carrier, and has just one nonzero coordinate, of weight $A(m/d)$. This is an upper bound relative to all prime bases, not an unconditional relative frequency among occupied rays.

**Conditional on [Bateman–Horn](https://doi.org/10.1090/S0025-5718-1962-0148632-7)**, every compatible exact mask occurs with asymptotic
$$
\frac{\mathfrak S(S)}{\prod_{(d,j)\in S}j}
\frac{X}{(\log X)^{|S|+1}},\qquad
\mathfrak S(S)=\prod_\ell
\frac{1-\nu_S(\ell)/\ell}{(1-1/\ell)^{|S|+1}}.
$$
Use the conjecture on $X$ and the selected carrier polynomials. Requiring any additional irreducible carrier costs another log factor by the unconditional sieve (or is locally impossible for large $p$), so deleting all such coincidences does not change the leading constant. This includes the empty mask with coefficient one. The constant for a signature is the sum of these constants over precisely its size-$r(v)$ compatible preimages. Larger preimages do not affect its leading term. Cofactor and horizon are fixed throughout.

## 3. Three explicit tests

* **Four-way obstruction, not a graph of incompatible pairs.** At $m=144,H=1$, mark $d=6,12,18,24$ in that order and set all other labels absent. For the four marked polynomials plus $X$, every residue mod 5 is a root: the four coefficients exhaust the nonzero residues. Every proper mask passes: at 2 and 3 each selected carrier is 1, and at primes at least 5 the $1+|S|\le4$ linear roots cannot exhaust the field. All 15 proper masks actually occur **unconditionally**, at the following prime bases, in increasing binary mask index with $d=6$ least significant:
  `439, 257, 1181, 601, 587, 367, 829, 1381, 227, 283, 463, 773, 197, 3527, 2099`.
  All other labels really are composite at these bases. The weights are $10,6,5,4$; the bases 257 and 463 share the unmarked count 10 although their masks are $\{6\}$ and $\{12,24\}$.
* **Two marked channels combine into a new exponent.** At $m=12,H=3,p=173$ the entire mask is $\{(2,1),(6,1)\}$. The multiplicity vector is $(7,2,0)$. The 2 at exponent two comes from spending both carriers, not from any exponent-two carrier.
* **Arbitrary finite marked cubes, conditional on Bateman–Horn.** For $m=2,p>3$, $A(2p^a)=2[2p^a+1\text{ is prime}]$. All even exponents force divisibility by 3. The odd polynomials $1+2X^j$ are irreducible by Eisenstein at 2 applied to their reciprocals. Every finite mask on odd exponents is compatible: evaluate at $X=-1$ to leave every chosen factor and $X$ nonzero at every prime. Thus a prefix, even a long all-zero prefix, does not determine any further odd bit under Bateman–Horn. This says nothing about an infinite prescribed pattern.

## 4. Three archived transfers and the tournament dictionary

* [March S245 pair-stabilizer census](https://github.com/eliottcassidy2000/math/commit/f14122f48d3b7e22576f96968c07fc5b00ce2549): physical edge classes can merge into one unmarked neighbor. Here put each carrier bit on its own permanently marked tournament arc. Mask flips are literal single-arc reversals, and the induced subgraph on the four marks above is a four-cube with its top removed. The unmarked read is $V$, not ordinary tournament isomorphism; it is noninjective even before going to the A000568 quotient. This does not match primes to consecutive mutation steps.
* [July S65 rotation-orbit closest-approach synthesis](https://github.com/eliottcassidy2000/math/commit/646270ddd12a364d6ee4cf8b91cd9a8d19cbbea2): whether a particular residue is absent matters, not just scalar size. Here the missing object is a surviving residue for the roots of the entire marked set mod $\ell$; pairwise survival does not imply joint survival. The runner metric is not transferred.
* [October weight-one Frobenius sheet split](https://github.com/eliottcassidy2000/math/commit/ca24324f176c11ee178a2c0709325394ebfe7a1e): retain the active sheet until the final read. Here retaining the irreducible labels before summing $V$ is what allows the CRT resultant argument and the correct leading sieve exponent. No modular-form congruence is being imported.

Carmichael relevance: for $p>m+1$, a singleton is possible only if a smaller $A(m/D_T)=1$ already occurs. The unresolved direct branch is $p-1\mid m$ with a *p-containing* witness but just one p-free residual inverse. The finite-mask result does not settle that branch, nor does it make any assertion about a growing horizon.

## Exact replay (JavaScript)

The independent inverse enumerator lists all primes (q) with (q-1mid t) and directly exhausts prime-power choices for (A(t)); it does not use the carrier splitting. Expected result: 2812 cross-checks, plus direct mask, residue and collision assertions.

```javascript
console.log((()=>{
function assert(x,msg){if(!x)throw Error(msg)}
function prime(n){if(n<2||n%1)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function divs(n){const r=[];for(let d=1;d*d<=n;d++)if(n%d===0){r.push(d);if(d*d!==n)r.push(n/d)}return r}
const memo=new Map();
function inverseCount(t){
  if(memo.has(t))return memo.get(t);
  const ps=divs(t).map(d=>d+1).filter(prime).sort((a,b)=>b-a);
  function sum(i,left){
    if(i===ps.length)return +(left===1);
    const p=ps[i];let z=sum(i+1,left);
    for(let w=p-1;left%w===0;w*=p)z+=sum(i+1,left/w);
    return z;
  }
  const z=sum(0,t);memo.set(t,z);return z;
}
function read(m,p,H){
  const S=[];
  for(const d of divs(m))if(d%2===0)
    for(let j=1;j<=H;j++)if(prime(d*p**j+1))S.push([d,j]);
  const V=Array(H+1).fill(0);
  function scan(i,D,J){
    if(i===S.length){V[J]+=inverseCount(m/D);return}
    scan(i+1,D,J);
    const [d,j]=S[i];
    if(J+j<=H&&m%(D*d)===0)scan(i+1,D*d,J+j);
  }
  scan(0,1,0);return [S,V.slice(1)];
}
const req=[6,12,18,24], pp=[439,257,1181,601,587,367,829,1381,227,283,463,773,197,3527,2099];
let n=0;
for(let m=1;m<=36;m++)for(let p=m+2;p<=199;p++){
  if(!prime(p))continue;
  const V=read(m,p,2)[1];for(let j=1;j<=2;j++){
    assert(V[j-1]===inverseCount(m*p**j),[m,p,j]);n++;
  }
}
for(let b=0;b<15;b++){
  const p=pp[b],expected=req.filter((_,i)=>(b>>i)&1);
  const [S,V]=read(144,p,1);
  assert(prime(p)&&p>145&&JSON.stringify(S.map(z=>z[0]).sort((a,b)=>a-b))===JSON.stringify(expected),[b,p,S]);
  assert(V[0]===inverseCount(144*p),[p,V]);n++;
}
assert(read(144,257,1)[1][0]===10&&read(144,463,1)[1][0]===10,"collision");
for(let x=0;x<5;x++)assert(x*req.reduce((t,d)=>t*(1+d*x)%5,1)%5===0,"mod 5");
const [S,V]=read(12,173,3);assert(JSON.stringify(S.sort())==="[[2,1],[6,1]]"&&V.join()==="7,2,0","12-ray");
for(let j=1;j<=3;j++){assert(V[j-1]===inverseCount(12*173**j),"12 inverse");n++}
return n;
})());
```
