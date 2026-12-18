# Unselected Kummer banks cannot lower the optimum, but have a different noise law

[Shannon's exact unselected-bank quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/1d25076c45192d159af5613faf496d8be6d6c3e8/abstract-concepts/kummer-unselected-bank-all-orders-joint-rank-law.md) treats noiseless span. The [selected noisy-bank result](https://github.com/eliottcassidy2000/math/blob/dfba0ea53b24510eb7e707e7a890b5b16b09e78d/research/kummer-full-recovery-fault-banks-local-code-law.md) gives the optimal length when every prime kills nuisance. Here that same optimum holds even if nuisance can be canceled only jointly. Random-bank success probabilities still change substantially.

**Why the Kummer nuisance group splits.** Let G=(Z/m)^P/(m/2)R in the even case, with R the squarefree quadratic discriminant relations of [the Kummer classification](https://github.com/eliottcassidy2000/math/blob/645173cd8e90934dd90e3029de60ea9addb4af41/research/gilbreath-signed-shell-even-kummer-exact-obstruction.md), and U the nuisance coordinate subgroup. On odd primary components there are no relations, so U splits by coordinates. If v₂(m)=1, the 2-part is a vector space quotient and every U₂ splits. If v₂(m)≥2, R is a **coordinate subspace**: every odd supported prime dividing m already has its own positive quadratic discriminant dividing m, since that discriminant is p or 4p. No odd prime outside m can occur in a relation. A squarefree product containing 2 has discriminant 8 times an odd squarefree number, so the 2-coordinate is allowed exactly when 8|m, again as its own coordinate relation. Thus at all primary components U is a direct summand. The same is immediate at odd character order.

Take a complement A to U. In an unselected bank that recovers the marked quotient despite t whole-report errors and e erasures, restrict inputs to A. It must already be a distance-D code there, D=2t+e+1, even before imposing ambiguity from other nuisance values. This supplies the same lower bound as for selected banks. Conversely the selected construction attains it. The splitting is important: the statement need not extend to arbitrary finite abelian extensions without it.

**Exact noisy probability, cubic two marks and one nuisance.** Take G=F₃³, U one coordinate line. An unselected report is a uniformly distributed row among 27 row vectors by the cited Chebotarev law, and row scaling is irrelevant. There are 13 nonzero projective row directions, each with multiplicity 2, and one zero row. For each allowed relative difference x∉U up to scalar (12 directions), a bank's distance is the sum of multiplicities of rows not annihilating x. Enumerate the row-direction multiplicities and weight by the multinomial count times 2^(number of nonzero rows). This gives exact counts of successful ordered banks; divide by 27^n:
```
n   D≥1       D≥2       D≥3       D≥4
2   48         0         0         0
3   11856      192       0         0
4   455520     107712    384       0
5   13648800   8049600   193920    0
6   381068688  311292480 93102720  92160
```
D=3 means one wrong report and no erasures. It needs four primes in the optimized cubic bank, but only 384/531441 of unselected four-prime banks work. At this optimal length every successful bank is already nuisance-killing: puncture down to the two remaining coordinates after two arbitrary deletions. Both marked dimensions must be recoverable, so the nuisance projection in those two reports must be zero. Every row occurs in such a surviving pair. The four projective directions on the two marked coordinates must then be used once each, giving 4!·2^4=384.

A direct replay for the table:
```js
const V=[];
for(let i=0;i<27;i++){
 const x=[i%3,(i/3|0)%3,i/9|0];
 if(x.find(z=>z)===1)V.push(x);
}
const X=V.filter(([a,b])=>a||b);
const K=V.map(v=>X.map(x=>+(v.reduce((s,y,i)=>s+y*x[i],0)%3!==0)));
for(let n=2;n<=6;n++){
 const F=[1n],W=Array(n+1).fill(0n),S=X.map(()=>0);
 for(let i=1;i<=n;i++)F.push(F.at(-1)*BigInt(i));
 function go(i,left,f,p){
  if(i===K.length){W[Math.min(...S)]+=F[n]/(f*F[left])*(1n<<BigInt(p));return;}
  for(let j=0;j<=left;j++){
   go(i+1,left-j,f*F[j],p+j);
   for(let k=0;k<S.length;k++)S[k]+=K[i][k];
  }
  for(let k=0;k<S.length;k++)S[k]-=(left+1)*K[i][k];
 }
 go(0,n,1n,0);
 if(W.reduce((a,b)=>a+b,0n)!==27n**BigInt(n))throw Error(n);
 console.log(n,...[1,2,3,4].map(d=>String(W.slice(d).reduce((a,b)=>a+b,0n))));
}
```
The counting theorem is about auxiliary character banks and their limiting proportion, not about identifying actual consecutive prime runs.
