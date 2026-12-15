# The missing-residue lift needs four seed positions per doubled class, or three when p = 1 mod 3

The [43-prime exact repair](https://github.com/eliottcassidy2000/math/blob/17341cef82abf69b7c0eb22c5bced36e21f841d5/research/ramanujan_roth_odd_prime_missing_residue_obstruction_repairs_at_43.md) uses seven positions in each doubled residue class to set its first two offset moments while keeping a pair split. The exact universal local minimum is **three when \(p\equiv1\pmod3\)** and **four at every other odd prime**, including 3. This is a seed-occupancy bound, not a uniform total-width result. Two positions can suffice for a particular target, with a precise square test.

## The split seed problem over the residue field

For prescribed \(S,Q\in\mathbb F_p\), seek \(n\) offsets \(h_i\) with sum \(S\) and square sum \(Q\), and require two different offsets (so the paired move has unit multiplier). The answer at widths two through four is:

- \(n=2\): exactly when \(2Q-S^2\) is a nonzero square, by \((h_1-h_2)^2=2Q-S^2\).
- \(n=3,\ p>3\): let \(R=Q-S^2/3\). Every \(R\ne0\) works. For \(R=0\) it works exactly when \(p\equiv1\pmod3\).
- \(n=3,\ p=3\): if \(S\ne0\), every \(Q\) works. If \(S=0\), the only split possibility is \(Q=2\).
- \(n=4\): every target works for every odd prime.

For \(n\) prime to \(p\), subtract \(S/n\) from each entry, making the sum zero. The restriction of the dot-product quadratic form to that hyperplane is nondegenerate: its orthogonal complement is the constant vector, which is outside the hyperplane. For \(n=3\) the form is \(2(x^2+xy+y^2)\). A nondegenerate binary form represents every nonzero value: diagonalize, then the two affine square-value sets in the equation have size \((p+1)/2\) and intersect. Its zero has a nonzero representation exactly when \(X^2+X+1\) has a root, which for \(p>3\) is exactly \(3\mid p-1\). For \(n=4\), diagonalize the nondegenerate ternary form. A nonzero target is represented by the first two diagonal terms; a nonzero isotropic vector is obtained by setting the third variable to one and solving for the negative of its coefficient with the first two. In both cases the vector on the original hyperplane is nonzero and therefore not constant. When \(p=3,n=3\), fixing the sum and translating every \(h_i\) by the same scalar changes \(Q\) by \(2S\) times that scalar, without changing whether the vector is split. If \(S=0\) the quadratic reduces to \(- (x-y)^2\), with the zero solutions exactly constant.

Two cannot work universally at any odd prime. Three cannot work universally at primes \(p\equiv2\pmod3\) (take \(Q=S^2/3\)), or at \(p=3\) (take \(S=Q=0\)). This proves sharpness in the required split chart. An unsplit seed might still lift by a different method.

## Insert the smaller seed in the confluent moment lift

As in the [original repair](https://github.com/eliottcassidy2000/math/blob/17341cef82abf69b7c0eb22c5bced36e21f841d5/research/ramanujan_roth_odd_prime_missing_residue_obstruction_repairs_at_43.md#how-to-lift-a-singular-finite-seed), normalize the changes of the first \(p-1\) moments by \(p\) and of the \(p\)-th moment by \(p^2\). At an entry \(s+p h\) the change is, modulo \(p^2\), \(v_s h+p v'_s h^2/2\), with \(v_s=(1,2s,\dots,(p-1)s^{p-2},s^{p-1})\). At \(p=3\) add \(3h^3\) in the last coordinate. Its second-digit contribution depends only on the required sum of \(h\) modulo 3. It can therefore be carried on the known side of the second-digit linear system.

Suppose the normalized first-digit target is in the span of the occupied residue columns \(v_s\), and there are \(m\) missing classes. Choose \(m\) distinct occupied classes to double, each with enough positions for the locally required split. At all other classes one slot is enough to set the first-digit sum. The columns \(v_s\) and the \(m\) selected \(v'_s\) are a basis by confluent Vandermonde. The derivative-component targets in the next digit are square sums; set them with the split seeds above and pad any unused positions by zero. Make the required sums exact at the first integer seed lifts by changing one representative by a multiple of \(p\); these changes do not affect its residue, its square sum, or the split. Then adjust the \(v_s\) components of the second digit by single \(p\)-steps on offsets. At higher precision use one single \(p^2\)-step per occupied class and opposite \(p\)-steps on a split pair in each doubled class. The normalized output divided by \(p^2\) has modulo-\(p\) columns \(v_s\) and \((h_i-h_j)v'_s\). All higher terms vanish at that modulus; at 3 the extra \(3h^3\) also contributes nothing to these columns, because moving \(h\) by a multiple of 3 changes \(h^3\) by a multiple of 9. Unit Hensel solves the exact residual.

So the old seven-entry requirement at every doubled class can be replaced by the actual two-/three-/four-entry tests, with an arbitrary choice of \(m\) doubled classes for which those tests are met (the required \(Q\) is computed in that chosen confluent basis). The gain is in arranging distinct second digits, not in making an unavailable source position legal. This is a concrete role for the cubic roots of unity: they decide whether a two-dimensional sum-zero packet has a nonconstant zero of its quadratic form.

For context compare the [unsigned odd-prime marked moment chart](https://github.com/eliottcassidy2000/abstract-structures/blob/4a0400ca252de970d305e5c00a20697b986c1c08/abstract-concepts/frobenius-moment-normalization-one-mark-per-residue.md), [refining an unsplit class](https://github.com/eliottcassidy2000/abstract-structures/blob/d474e72d4dca6d700c4efec197ec1cf006b93ba4/abstract-concepts/refine-an-unsplit-residue-before-lifting.md), and [Witt shell contrast](https://github.com/eliottcassidy2000/abstract-structures/blob/5cca1a5ab149a7235d838e3cca636e40153fe3ca/abstract-concepts/filtered-witt-value-lift-and-projective-shell.md). Replay: enumerate split square sums at zero sum for widths 2–4 at 13 primes through 43 and check the two exceptional nonzero sums at \(p=3\).

```js
function seeds(p,n,S) {
 const distinct=new Set(), all=new Set(), xs=[];
 function visit(left,sum,sq){
  if(left===1){
   const z=(S-sum%p+p)%p,Q=(sq+z*z)%p;
   all.add(Q);if(xs.some(x=>x!==z))distinct.add(Q);return;
  }
  for(let x=0;x<p;x++){xs.push(x);visit(left-1,sum+x,sq+x*x);xs.pop();}
 }
 visit(n,0,0);return [all.size,distinct.size];
}
let checks=0;
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43]){
 const s2=seeds(p,2,0),s3=seeds(p,3,0),s4=seeds(p,4,0);
 if(s2[1]!==((p-1)/2)||s4[1]!==p||s3[1]!== (p===3 ? 1 : p%3===1 ? p : p-1))throw Error([p,s2,s3,s4]);
 for(let s=0;s<p;s++){
   if(s===0)continue;
   // For n=2,4 this is translation of the checked table. For n=3 only p=3 is untranslatable.
   if(p===3 && seeds(p,3,s)[1]!==p)throw Error([p,s]); 
 }
 checks++;
}
console.log(checks);
```

## The p=43 target itself only needs two entries per doubled class

The [independent three-/four-entry argument](https://github.com/eliottcassidy2000/math/blob/bbb660714deb3303899e12d92febc96363811608/research/roth_odd_prime_missing_residue_repair_three_or_four_entries_20261215.md) agrees on the uniform cutoff. For the named p=43 target with missing classes 0 and 10 and tripled class 27, the sharper two-entry condition already works if we choose the doubled classes. Start with just the one required offset h_s per occupied class. Project the next normalized residual onto the missing Vandermonde coordinates; the result is (16,16). For the classes 1 and 3, the required first sums are 34 and 16. In the missing coordinates the derivative at an occupied s has entries 1/s and 1/(s−10): differentiate 1−(s−r)^(p−1) at s≠r. Solving the two-by-two system gives changes in half the square sums of 29 and 4. The two square-test discriminants are 25 and 14, with square roots 5 and 10 modulo 43. Choose offsets (41,36) in class 1 and (13,3) in class 3. They have distinct entries and the required sums and square sums. Exact integer representative sums can be restored with multiples of 43, and the confluent unit lift then applies.

At this target, the replay finds 193 of the 820 choices of two doubled classes passing both two-slot tests. It counts possible *split supports* for this fixed occupancy vector, not distinct global solutions.

```js
const p=43n, m=p**4n, mod=(a,q=p)=>(a%q+q)%q;
function pow(a,n,q){let r=1n; a=mod(a,q);while(n){if(n&1n)r=r*a%q;a=a*a%q;n>>=1n;}return r;}
const inv=a=>pow(a,p-2n,p), occ=Array.from({length:43},(_,i)=>BigInt(i)).filter(s=>s!==0n&&s!==10n);
const k=s=>s===27n?3n:1n;const coeff=[], target=[]; 
for(let j=1n;j<=p;j++){const t=j<p-1n?0n:j===p-1n?-p:p-2n*p*p;target.push(t);let base=0n;for(const s of occ)base+=p*k(s)*pow(s,j,m);const d=j===p?p*p:p;const w=mod(t-base,m);if(w%d)throw Error('first target not integral');coeff.push(w/d%p);}
function dual(v,r){
 let y=v[0]-v[42];for(let j=1n;j<p;j++)y-=pow(r,p-j,p)*v[Number(j-1n)]*inv(j);return mod(y);
}
const hs=occ.map(s=>dual(coeff,s));if(dual(coeff,0n)||dual(coeff,10n))throw Error('bad seed');
const resid=[];
for(let j=1n;j<=p;j++){
 let base=0n;occ.forEach((s,i)=>{base+=(p*k(s)-1n)*pow(s,j,m)+pow(s+p*hs[i],j,m);});
 const d=j===p?p**3n:p*p;const w=mod(target[Number(j-1n)]-base,m);if(w%d)throw Error('second target not integral');resid.push(w/d%p);
}
const R0=dual(resid,0n),R1=dual(resid,10n);
let count=0;const picks=[];
for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++){
 const a=occ[i],b=occ[j], x=inv(a),y=inv(b),z=inv(a-10n),w=inv(b-10n);
 const det=inv(x*w-y*z),da=mod((R0*w-R1*y)*det),db=mod((x*R1-z*R0)*det); // delta Q / 2
 const D1=mod(hs[i]*hs[i]+4n*da),D2=mod(hs[j]*hs[j]+4n*db);
 if(pow(D1,21n,p)!==1n||pow(D2,21n,p)!==1n)continue;
 if(picks.length<5)picks.push([a,b,hs[i],hs[j],da,db,D1,D2].map(Number));count++;
}
console.log({count,picks,R0:Number(R0),R1:Number(R1)});
```
