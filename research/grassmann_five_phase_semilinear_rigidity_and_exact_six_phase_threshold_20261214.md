# Six multiplier phases are the first to hide a non-semilinear direction bank

There are two thresholds in the [coherent colored-hit comparison](https://github.com/eliottcassidy2000/math/blob/725b4dc425faaeff9358f0f0f94bf85cb819f625/research/grassmann_coherent_ray_hit_law_power_alias_and_additive_repair_20261214.md). **Five** phases can hide a projective difference by an actual Frobenius, but **six** are required for a difference not accounted for by *any* semilinear projectivity. For five phases in odd characteristic, even projective equivalence always holds. This supersedes the proposed [F₂₈₁ threshold witness](https://github.com/eliottcassidy2000/abstract-structures/blob/7bf7d5cf7f7713845c47c235d611528b07d690a5/cards/marked-ray-escape/five-phase-alias.md), which is projectively matched by \((x-37)/(x-1)\).

## Universal five-phase reduction

Normalize to \(\infty,0,1\). Write \(f(x)=x^u\), \(\chi(x)=x^{u-1}\). Assume the phase image is \(\mu_5\), and write \(\zeta\) for a primitive fifth root. If \(x\) moves, the compatibility with 1 forces
\[
 x=\frac{1-c}{a-c},\quad f(x)=ax,\qquad
 a,c\in\mu_5\setminus\{1\},\ a\ne c.
\]
In particular the twelve candidates lie in \(K=\mathbb F_p(\zeta)\). Fix one such mover. Every nonzero fixed slope \(s\ne1\) must then have the form
\[
 s=x\frac{a-b}{1-b},\quad b\in\mu_5\setminus\{1,a\},
\]
so it too lies in \(K\). A whole compatible bank is recovered from its candidate points by pairwise tests; a pair \(x,y\) can coexist only if
\[
 f(x)-f(y)=b(x-y)
 \quad\text{for some }b\in\mu_5.
\]
This is deliberately an overapproximation: it doesn't ask that \(b\) be the actual character of \(x-y\). Proving projective equivalence for every compatible clique in this larger finite bank suffices.

Run the finite candidate-and-frame test first over \(\mathbb Q[\zeta]\), with algebraic integers represented by four coefficients modulo \(1+\zeta+\cdots+\zeta^4=0\), not by floating point or a sample prime. Test each point and its target in homogeneous fractions with the same denominator. Take norms of every nonzero determinant or pair-test discrepancy involved in constructing the compatibility graph. The only prime divisors are **2, 5, 11**. Outside them, reduction cannot introduce new adjacencies. The resulting candidate graphs have 252 compatible cliques with a named mover, up to three extra points beyond \(\infty,0,1\). Every clique has a projective match over the cyclotomic field. The matching is checked by normalizing an ordered frame of the target and comparing it to a fixed ordered frame of the source; it reduces at any characteristic where the actual points of those two banks are distinct. This establishes projective equivalence in all nonexceptional characteristics, including extensions.

Characteristic 5 admits no five phases. In characteristic 11, \(K=\mathbb F_{11}\) and the possible restricted exponents modulo 10 are \(1,3,7,9\). In characteristic 2, \(K=\mathbb F_{16}\) and the possible restricted exponents modulo 15 are \(1,4,7,13\). At the non-Frobenius exponents in those two lists, a direct check of \(f(x-1)=f(x)-1\) gives **no moving candidates**. In \(\mathbb F_{16}\) use the polynomial \(X^4+X+1\) for the check. The remaining exponent 4 is Frobenius, so never creates a non-semilinear alias.

There is a genuine projective (but semilinearly equivalent) five-phase pair over \(\mathbb F_{16}\). In the binary polynomial addresses for \(X^4+X+1\), take \(\{\infty,0,1,2,3,8\}\) and its fourth powers \(\{\infty,0,1,2,3,15\}\). In base-36 encoding (g denotes infinity), the least sorted frame signatures are \(\texttt{01238g}\) and \(\texttt{0123cg}\). Thus it is important to name which equivalence is being excluded. Four-phase projective rigidity was established [separately](https://github.com/eliottcassidy2000/math/blob/98660a2fd1cb50df116a102cc2e321ea79cdfa58/research/grassmann_quartic_multiplier_phase_rigidity_and_six_direction_banks_20261214.md).

## Six phases: a genuine example over the prime field

Over \(\mathbb F_{73}\), \(f(x)=x^{13}\) is a permutation and has \(72/\gcd(72,12)=6\) multiplier phases. It sends \(17\) to \(56\) and \(16\) to \(55\), so it preserves all differences on \(\{\infty,0,1,17\}\), with image \(\{\infty,0,1,56\}\). Their unordered cross-ratio orbits are
\[
 \{17,31,33,41,43,57\},\qquad
 \{5,18,30,44,56,69\}.
\]
These are disjoint and the field is prime. This proves the exact six-phase non-semilinear threshold.

## Cyclotomic replay

```js
const one=[1,0,0,0], zero=[0,0,0,0];
const Z=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[-1,-1,-1,-1]];
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const mul=(a,b)=>{
 let c=[0,0,0,0,0];
 a.forEach((x,i)=>b.forEach((y,j)=>c[(i+j)%5]+=x*y));
 return c.slice(0,4).map(x=>x-c[4]);
};
const prod=(...A)=>A.reduce(mul,one), is0=a=>a.every(v=>v===0);
const D=(x,y)=>sub(mul(x[0],y[1]),mul(y[0],x[1]));
const eq=(x,y)=>is0(D(x,y));
const bad=new Set();
function determinant(A){
 if(A.length===1)return A[0][0];
 return A[0].reduce((v,x,j)=>v+(-1)**j*x*determinant(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
}
function register(a){
 if(is0(a))return;
 let n=Math.abs(determinant(Z.slice(0,4).map(x=>mul(a,x))));
 for(let p=2;p*p<=n;p++)if(n%p===0){bad.add(p);while(n%p===0)n/=p}
 if(n>1)bad.add(n);
}
const W=[];
for(let i=1;i<5;i++)for(let j=1;j<5;j++)if(i!==j){
 const x=[sub(one,Z[j]),sub(Z[i],Z[j])];
 W.push({i,x,y:[mul(Z[i],x[0]),x[1]]});
}
function adjacent(g,h){
 const x=D(g.x,h.x), y=D(g.y,h.y);
 register(x);register(y);let ok=false;
 for(const b of Z){const f=sub(y,mul(b,x));register(f);if(is0(f)&&!is0(x))ok=true}
 return ok;
}
const basics=[[one,zero],[zero,one],[one,one]];
function norm(A,i,j,k){
 return A.map(x=>[prod(D(x,A[j]),D(A[k],A[i])),prod(D(x,A[i]),D(A[k],A[j]))]);
}
function same(A,B){
 const X=norm(A,0,1,2);
 for(let i=0;i<B.length;i++)for(let j=0;j<B.length;j++)if(i!==j)
 for(let k=0;k<B.length;k++)if(k!==i&&k!==j){
  const Y=norm(B,i,j,k);
  if(X.every(x=>Y.some(y=>eq(x,y))))return true;
 }
 return false;
}
let count=0,max=0;
for(const w of W){
 const fixed=Z.flatMap((b,i)=>{
  if(i===0||i===w.i)return [];
  const x=[mul(w.x[0],sub(Z[w.i],b)),mul(w.x[1],sub(one,b))];
  return eq(x,basics[2])?[]:[{x,y:x}];
 });
 const A=[...W.filter(x=>x!==w),...fixed].filter(x=>adjacent(w,x));
 const e=A.map(x=>A.map(y=>adjacent(x,y)));
 function go(i,T){
  const B=[w,...T.map(j=>A[j])];
  if(!same([...basics,...B.map(t=>t.x)],[...basics,...B.map(t=>t.y)]))throw Error("alias");
  count++;max=Math.max(max,B.length);
  for(let j=i;j<A.length;j++)if(T.every(k=>e[k][j]))go(j+1,[...T,j]);
 }
 go(0,[]);
}
if(count!==252||max!==3||[...bad].sort((a,b)=>a-b).join()!=="2,5,11")throw Error("census");
```

This is a finite marked comparison theorem. The three separate tests are: compatibility of named difference marks, projective equivalence after choosing a valid frame (including the zero determinant of a point paired with itself), and allowing or disallowing an ambient Frobenius. The theorem does not infer arithmetic descent over number fields.

### First field at the six-phase threshold

The F₇₃ witness is also the first finite field size admitting a six-phase non-semilinear alias. A six-phase unit power needs \(q\equiv1\bmod12\): \(6\mid q-1\), and \(u-1\) is even in odd characteristic, so \(4\mid q-1\). Below 73 the only prime powers to check are 13,25,37,49,61. The exponents must be \(1+j(q-1)/6\), for \(j=1,5\), retaining units and discarding any already-Frobenius exponent. The complete normalized moving-bank census is short:

| \(q\) | Remaining exponents | Number of normalized banks with a mover |
|---:|---|---|
| 13 | 11 | 2 |
| 25 | none (\(u=5\) is Frobenius) | 0 |
| 37 | 7,31 | 0,0 |
| 49 | 41 | 2 |
| 61 | 11 | 2 |

For each row retain the \(x\ne0,1\) winning \(f(x-1)=f(x)-1\); there are exactly two candidates in each listed exponent. Test the difference of the two candidates, then compare the frames of each possible subset containing a mover. In degree two, for 49, use \(\mathbb F_7[T]/(T^2-3)\) and permit applying Frobenius to the target before the frame check. All resulting candidates projectively or semilinearly match. At 73 there is the stated witness (and the inverse comparison with exponent 61 sends cross-ratio 5 to 33 in the same two distinct projective orbits). This cutoff is for *six phases*, not a claim that no higher-phase alias exists over a smaller field.
