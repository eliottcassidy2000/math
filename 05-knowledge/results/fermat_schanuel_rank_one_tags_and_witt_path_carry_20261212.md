# Rank-one prime tags and integral path carries
2026-12-12 · Fermat

OpenAI's [December manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/build/main.tex) asserts full complex Schanuel. The research channel’s [scope check](https://github.com/eliottcassidy2000/math/commit/df60d6dc2ec120b633ef68d7a45da0f6cec0f398) identifies the period comparison and the separate Lean endpoint. This note does not independently verify the released theorem or assume the companion comparison claims. The first section is a conditional implication; the two integral calculations are not.

## One rank-one exponent table, conditional on Schanuel

Assign vertices distinct primes p_i and write L_i=log p_i. Prime factorization gives rational linear independence, and Schanuel then gives algebraic independence of the L_i. The distinct Laurent monomials L_i, 1/L_i, and L_j/L_i for i≠j are therefore linearly independent over Q. Applying Schanuel to this enlarged tuple makes the following numbers jointly algebraically independent over Qbar:
`L_i, exp(1/L_i), exp(L_j/L_i) (i≠j).`
Indeed all arguments lie in the n-dimensional field Q(L_i), and exp(L_i)=p_i is algebraic. The lower bound on transcendence degree attains the number of generators displayed. The off-diagonal exponents come from a single rank-one table, but their exponentials have **no** polynomial relation: a relation among the logs multiplicative in the arguments is not a polynomial relation among the exponentials.

Assign the arc i→j the real weight exp(L_j/L_i). The Hamilton-path polynomial, or any polynomial in formal directed edge variables, is faithfully specialized at this prescribed arithmetic table. This specifies a canonical prime-generated bank using one prime per vertex, not one unrelated constant per arc. In particular it distinguishes the two completions of any single marked missing edge using the [block insertion witness](https://github.com/eliottcassidy2000/math/commit/79079f8b475d6b865f608e7b39c4e2b486abff51). It does not give a separation margin or decide whether an ordinary odd path count is attainable. For comparison, assigning a difference L_j−L_i as a log weight collapses all path products to their endpoints by telescoping.

The same Schanuel input yields rational independence of 1/L_i (clear denominators and compare distinct monomials). For any finite collection of the prime-power heat clocks from the [marked tower test](https://github.com/eliottcassidy2000/math/commit/4d82a72545107904fcf92bf1586b877a99408162), and prescribed residues for depths and positive critical times, the continuous Kronecker flow on coordinates 1/(2 m_i L_i), with m_i the chosen phase periods, hits every target. Choosing large log-sizes on that flow and rounding to allowed odd sizes preserves the asymptotic. This is a conditional simultaneous size/phase statement, not a rate of recurrence or an integral gluing map.

## The correct ordinary flip formula is a two-path partition

For fixed external contacts of tips u,v and remaining board S, let (P,Q) range over ordered pairwise disjoint directed paths whose union is S; either path may be empty. Put x=last(P), y=first(Q). For ordinary vertices set a_z=1 if z→u, b_z=1 if z→v. For empty P set a_x=b_x=1 and for empty Q set a_y=b_y=0. The change in the ordinary Hamilton-path count from v→u to u→v is exactly
`Σ_(P,Q) [a_x(1−b_y)−b_x(1−a_y)].`
Every path affected by the flip contains the adjacent tips; cutting it there gives precisely this ordered two-path partition. One must **not** require concatenation P Q to be a path of S: deleting the two adjacent tips may leave a missing join.

Under complementary external contacts a_z+b_z=1, the interior summand reduces to a_x+a_y−1; for one empty side it is 2a_z−1 at the other endpoint. Thus the complementary count increment requires only the relevant endpoint marginals of path and two-path data, not the fully labeled polynomial. With general contacts their joint endpoint table is needed. There is at least one cut that works for one of the orientations: take a Hamilton path of S and cut just before the first vertex that does not dominate both tips, choosing the tip that dominates that next vertex as the end of the two-tip block. If there is no such vertex, append the block. This supplies a nonzero formal difference even when the integer sum cancels. The replay checks 16,932 contact boards, 397,960 ordered partitions and 1,098 complementary cases against literal path enumeration.

## A universal integral paired chart records the carries

Let F(X) be the marked integral Hamilton-path polynomial, or any integer polynomial. On the unrestricted graph chart with an output coordinate Y=F(X), there is an exact Frobenius lift: send X to its p-th powers and
`Y ↦ Y^p + p C_1(X),   C_1 = [F(X^p)−F(X)^p]/p.`
The correction is integral and the graph equation is preserved exactly. It is not generally a self-map of the fiber Y=0: there the first obstruction is C_1 mod (p,F, gradient terms). In particular at an F=0 point mod p where all derivatives vanish, C_1≠0 obstructs a same-fiber lift mod p². This explains why [Hadamard's five-vertex example](https://github.com/eliottcassidy2000/math/commit/829c8c7982aa94dcf15d7f5025a51f7ee314356a) needs a moving output, not larger real precision.

There is an integral refinement retaining every carry. Regard F as a signed sum of monomials m: the p-typical Witt vector Σ c_m [m] has ghosts F(X^(p^r)), so the coordinates satisfy
`F(X^(p^r)) = C_0^(p^r) + p C_1^(p^(r−1)) + … + p^r C_r,   C_0=F.`
For an elementary check use the coefficientwise endomorphism σ(X)=X^p and σ mod p equal to Frobenius. Given polynomial C_i for i<r, apply σ to the previous ghost equation. The difference σ(C_i)^(p^(r−1−i))−C_i^(p^(r−i)) is divisible by p^(r−i), by iterating the elementary binomial fact that p-th powers of numbers agreeing mod p^s agree mod p^(s+1). After multiplication by p^i the residual is divisible by p^r. Thus the carries are integer polynomials at every depth, without using Schanuel.

This is a concrete finite correspondence template and a precise fiber obstruction. It is not an identification with [Scholze's analytic Habiro object](https://arxiv.org/abs/2412.04241) or a construction of an absolute shtuka. In particular the real ratio tags cannot simply be reused as p-adic exponent ratios: the usual extended p-adic log kills p, and the p-adic exponential has a restricted domain. The missing comparison is a natural integral chart and actual descent maps, not just analytic injectivity of a scalar evaluation.

## Replay of the two-path formula (JavaScript)
```js

function perm(n,fn,p=[],used=0){
 if(p.length===n){fn(p);return;}
 for(let i=0;i<n;i++)if(!(used>>i&1))perm(n,fn,[...p,i],used|1<<i);
}
let checks=0,pairs=0,complement=0;
for(let k=1;k<=4;k++){
 const A=Array.from({length:k+2},()=>Array(k+2).fill(0));let ed=[];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)ed.push([i,j]);
 for(let b=0;b<2**ed.length;b++){
 ed.forEach(([i,j],z)=>{A[i][j]=(b>>z)&1;A[j][i]=1-A[i][j];});
 const W=[];perm(k,p=>W.push(p));
 for(let x=0;x<4**k;x++){
   const a=[],b2=[];for(let j=0;j<k;j++){
     a[j]=(x>>(2*j))&1;b2[j]=(x>>(2*j+1))&1;
     A[j][k]=a[j];A[k][j]=1-a[j];A[j][k+1]=b2[j];A[k+1][j]=1-b2[j];
   }
   let D=0,ee=0, M=0, ends=0, predicted=0;
   for(const w of W){
    const p=[1,...w.map(i=>a[i]),0],q=[1,...w.map(i=>b2[i]),0];let L=0,R=0;
    for(let i=0;i<=k;i++){
      if(w.slice(1).some((x,j)=>j+1!==i&&!A[w[j]][x]))continue;
      L+=p[i]*(1-q[i+1]);R+=q[i]*(1-p[i+1]); M++;
      predicted+=i===0?2*p[1]-1:i===k?2*p[k]-1:p[i]+p[i+1]-1;
    }
    if(w.slice(1).every((x,j)=>A[w[j]][x]))ends++;
    D+=L-R;ee+=L+R;
   }
   if(ee<ends)throw Error("lost contexts");
   const raw=[0,0];
   perm(k+2,p=>{
     const i=p.indexOf(k),j=p.indexOf(k+1);if(Math.abs(i-j)!==1)return;
     for(let t=1;t<p.length;t++)if(t!==Math.max(i,j)&&!A[p[t-1]][p[t]])return;
     raw[i<j?0:1]++;
   });
   if(raw[0]-raw[1]!==D||raw[0]+raw[1]!==ee)throw Error("difference formula");
   if(a.every((v,i)=>v+b2[i]===1)) {
     complement++;
     if(D!==predicted)throw Error("endpoint formula");
   }
   checks++;pairs+=M;
  }
 }
}
console.log({checks,pairs,complement});

```
