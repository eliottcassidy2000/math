# The projective Paley Gram by rational branch count and full splitting type

[Hadamard's genus threshold](https://github.com/eliottcassidy2000/math/blob/e5182fb2ad3d76d3e5ecd84355db9f45ecc30ba8/research/hadamard-projective-paley-all-orbit-genus-anchor-gap.md) averages over all splitting types and conditions on one named point. The [five-type genus-one table](https://github.com/eliottcassidy2000/abstract-structures/blob/558b83908ca462a0c7bf36acc1a9a2fe07d812f2/abstract-concepts/elliptic-paley-five-branch-splittings-and-reference-tilt.md) conditions on the whole splitting type. Both are specializations of an Euler product that gives the **two-site Gram entry at any even branch degree**, resolving either the count of rational branches or the entire orbit pattern.

Work over F_q of odd size q. Let B be uniformly weighted among reduced rational branch divisors of degree d=2g+2 in the specified stratum on the projective line. Let r be its number of rational branches, Q=q+1−r, and A the trace (of either twist when squared). Write N for the number of divisors in the stratum and C for the sum of products of the two fiber signs at two distinct named rational sites. Then
```
M = E[A²] = Q + q(q+1) C/N.
```
The diagonal contribution is Q. Each off-diagonal summand is the same by projective two-transitivity (rescaling a binary form or coordinates can flip both signs together, which does not change their product). For Q>0, choosing the twist split at a fixed unbranched reference gives signed mean −M/Q. The exact linear tilt by 1−a/Q applies within every fixed-r stratum, by the split-fiber counting argument of the genus-one table. These are local moments, not a rank test.

## Closed rational-branch-count formula

Write h=(q−1)/2. The unsigned stratum count is
```
N_(d,r) = binom(q+1,r) · [z^(d−r)] (1−qz²)/((1−qz)(1+z)^q).
```
For the signed entry C, the answer is zero when r is odd. If r=2s, put m=(d−r)/2; then
```
C_(d,2s) = (−1)^s binom(h,s)
            · [ binom(h+m,m) − q binom(h+m−1,m−1) ].
```
At m=0 the second term in brackets is zero. For every nonempty stratum with Q>0, the off-diagonal entry is zero **iff r is odd**, since for even r the bracket has the nonzero factor 1−2m (after multiplying by (h+m)/h). Thus all odd-r strata, at every genus, have M=q+1−r and anchored mean exactly −1. The even-r correction alternates by pairs of rational branches: in the fully split case its sign is (−1)^s; with at least two nonrational branches its sign is (−1)^(s+1). This parity law is invisible in the unconditional genus-gap formula.

### Proof of the two generating functions

For unsigned counting choose r from the q+1 rational points. Closed points of degree at least two correspond to monic irreducibles of degree at least two in the affine chart. Their squarefree product equals the usual monic-squarefree series (1−qz²)/(1−qz), divided by (1+z)^q to remove its affine rational factors. This gives N.

For C move the two sites to 0 and infinity. Only divisors avoiding both contribute; their monic polynomial f has degree d and f(0)≠0. The infinity sign is 1 and their product is χ(f(0)). For a monic irreducible P≠x put ε(P)=χ(P(0)). Extending multiplicatively gives
```
∏_(P≠x) (1−ε(P)z^deg P)^(-1) = 1.
```
Indeed the positive-degree coefficients sum a nontrivial quadratic character over all constant terms, with equal multiplicities. Since ε(P)²=1, the signed squarefree product is then ∏_(P≠x)(1−z^(2deg P))=(1−qz²)/(1−z²). The q−1 permitted rational roots have h signs of each kind. Weighting those factors by a variable u for rational branches replaces their factor (1−z²)^h by (1−u²z²)^h. Thus the required signed bivariate product is
```
(1−qz²)(1−u²z²)^h/(1−z²)^(h+1).
```
Reading z^d u^r yields the formula and sign.

## Full splitting vector in a product of one-variable coefficients

Let m_j specify the number of places of degree j. For j≥2 put
```
I_j = (1/j) Σ_(e|j) μ(j/e) q^e,
Δ_j = (1/j) Σ_(e|j, j/e even) μ(j/e) (q^e−1).
```
Then I_j is their total number and Δ_j is the difference between the ε=+1 and ε=−1 counts. For the two excluded affine rational sites use I_1=q−1 and Δ_1=0 for the signed sum. Write J_j^±=(I_j±Δ_j)/2. The signed and unsigned stratum counts are
```
C = ∏_j [t^m_j] (1+t)^J_j^+ (1−t)^J_j^-,
N = binom(q+1,m_1) ∏_(j≥2) binom(I_j,m_j).
```
For Δ_j take a root α of exact degree j and use ε(P)=χ_(q^j)(−α). Möbius inversion on the subfields keeps all roots of exact degree. In F_(q^e) the restricted character has sum zero when j/e is odd; when even it is one away from zero, with sum q^e−1. Divide by j conjugates per place. In particular an odd number of branch orbits of any odd degree forces the full-type off-diagonal entry to vanish. For d=4 the product recovers the five-type moment table instead of averaging the strata with r=0 together.

## Exact checks

The code below enumerates squarefree affine charts (including or excluding infinity) to verify the root-count formula, the signed entry at 0 and infinity, and the full second-moment numerator. Checks include genus two for q=3,5,7 and genus three for q=3. This is a vertical finite-field family identity and does not identify rational points or local-to-global descent.

```js
function audit(q,d){
 const C=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;};
 const mod=x=>(x%q+q)%q, tr=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
 const inv=Array.from({length:q},(_,x)=>Array.from({length:q},(_,j)=>j).find(j=>x*j%q===1)??0);
 function isSF(a){let v=a.slice(),b=tr(a.slice(1).map((c,j)=>c*(j+1)%q));while(b.length){const c=inv[b.at(-1)];while(v.length>=b.length){const k=v.length-b.length,l=v.at(-1)*c;for(let j=0;j<b.length;j++)v[j+k]=mod(v[j+k]-l*b[j]);tr(v);}[v,b]=[b,v];}return v.length===1;}
 const chi=new Int8Array(q).fill(-1);chi[0]=0;for(let x=1;x<q;x++)chi[x*x%q]=1;
 const out=Array.from({length:d+1},()=>[0n,0n,0n]);
 for (const i0 of [0,1]){const n=d-i0;
  for(let i=0;i<q**n;i++){let u=i,a=[];for(let j=0;j<n;j++){a.push(u%q);u=Math.floor(u/q);}a.push(1);if(!isSF(a))continue;
   let r=i0,v=1-i0,at0=0;
   for(let x=0;x<q;x++){let f=1;for(let j=n-1;j>=0;j--)f=(f*x+a[j])%q;if(!f)r++;v+=chi[f];if(x===0)at0=chi[f];}
   out[r][0]++;out[r][1]+=BigInt(v*v);if(i0===0)out[r][2]+=BigInt(at0);
  }
 }
 const qb=BigInt(q),h=(q-1)/2;
 for(let r=0;r<=d;r++){let n=0n;
  for(let i=0;i<=d-r;i++){const j=d-r-i,m=j===0?1n:j===1?qb:qb**BigInt(j)-qb**BigInt(j-1);n+=(-1n)**BigInt(i)*C(q+i-1,i)*m;}
  n*=C(q+1,r);
  const s=r/2,m=(d-r)/2;const b=r%2?0n:(-1n)**BigInt(s)*C(h,s)*(C(h+m,m)-qb*C(h+m-1,m-1));
  const moment=BigInt(q+1-r)*n+qb*BigInt(q+1)*b;
  if(out[r][0]!==n||out[r][1]!==moment||out[r][2]!==b)throw Error(JSON.stringify([q,d,r],null,0));
 }
 return out.map(v=>v.map(String));
}
for(const [q,d] of [[3,2],[3,4],[3,6],[3,8],[5,4],[5,6],[7,4],[7,6]]) console.log(q,d,audit(q,d));
```
