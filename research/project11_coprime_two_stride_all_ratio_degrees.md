# Two coprime successful strides determine every further rank-three output

This takes the [two-stride heavy-line census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d0b26a9a404605126f7078977a4fc63e63eac745/sources/fermat-project11-two-stride-heavy-line-joint-census.md) from two specified strides to an exact decision for **every** stride, for the same rank-three model packet. The [projective-degree cap](https://github.com/eliottcassidy2000/math/blob/c236b80e1b5f75a68e413dc93ce90bcf17387e85/research/project11_two_copy_projective_degree_direction_cap.md) limits the number of distinct directions in general. For coprime successful fields this note labels each successful stride and also computes every individual relative period.

Let W⊂F_(p^e) have F_p-dimension 3. Suppose distinct nonzero directions are recovered from spaced pairs with coprime fixed-field degrees a,b. The two heavy hyperplanes meet in a one-dimensional base line. Scale by a generator of that line. The two hyperplanes become U=span(1,u), V=span(1,v), and W=span(1,u,v). Here u∈F_(p^a), v∈F_(p^b); let their actual degrees be A,B, respectively. These are coprime integers ≥2. The actual degrees do not depend on the permissible choices of bases in U,V: replacing u by a base-field fractional linear transform generates the same field, and the same holds for v.

**Relative-period law.** For independent x,y∈W, the exact degree of x/y over F_p is A if both are in U, B if both are in V, and AB otherwise.

**Proof.** All ratios lie in F_(p^(AB)). If x/y is fixed by F^j, it is also fixed by F^(jA). This latter power fixes u, and moves v unless B divides j, by coprimality. Write x=x_0+c v and y=y_0+d v with x_0,y_0∈U and c,d∈F_p. When v moves to v', cross-multiplication gives (v'−v)(c y_0−d x_0)=0. If c or d is nonzero, that forces base-field dependence of x and y, a contradiction. Hence a ratio fixed by a stride j not divisible by B has both x,y in U. Likewise if A does not divide j both lie in V. A nonconstant ratio within U is a nondegenerate base-field fractional linear transform of u, with inverse, so has degree A; the same gives B in V. Every other ratio requires both divisibilities, proving the claim.

**Complete acquisition rule.** For a further stride with fixed degree c, if exactly one of A and B divides c, it returns the original direction for that field. If neither divides c, no two-dimensional subspace of W lies on a scalar line over F_(p^c). If both divide c, all three dimensions lie on that same scalar line: the two projective rows coincide and their coefficient rank three rules out a prime-field direction. Thus there is never a third direction, even if the ambient degree has further prime factors.

For the degree-30 model with actual A=2 and B=3, fixed degrees 2 and 10 return the first direction, 3 and 15 the second, while 1,5,6,30 give neither. The full projective pair-degree distribution on P(W) is also literal: there are binom(p+1,2) unordered pairs of degree A, the same number of degree B, and binom(p²+p+1,2)−2binom(p+1,2) of degree AB. At p=2 the split is 3,3,15. This uses distinct labelled phase addresses, not merely the tally of fields.

## What this says about the two normalized repairs

The [named p=13 model](https://github.com/eliottcassidy2000/math/blob/18fb0b63d7e3ed1b6887456d13beb14785d33c77/research/project11_degree_seven_binary_fano_exception_exact_census.md) deliberately reweights the two repair polynomials. Before imposing the Lean caps, the two normalized columns themselves are in F_p and have leading coefficients in F_p; the ratio of their normalized leaders therefore has degree one, not two or four. A single combined witness with a non-base relative scale is an extra choice. After requiring actual allowed membership one must inspect the coefficient ratio of the selected witness, or prove the caps and comparison map admit a proposed combination. Neither the quotient extraction nor the formal orders alone determines that ratio.

Archive principle: [relative periods and survival](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f735e83f3497b7f80add37b5f0d71fb137333ef7/notes/project11-normalized-stride-rank-joint-relative-period-moments.md) distinguish field degree from rank; [the joint heavy-line atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/5dba31bcb55aee2f369135c29c0bfe5710083f3c/abstract-concepts/frobenius-two-strides-shared-heavy-line-census.md) provides the common-line normalization; and the [rank-two CRT design](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md) motivates preserving each divisor constraint separately. No source-selected common pivot is claimed.

Finite replay on F_(2^6) and F_(2^12): all 120 divisor/packet combinations and 1,008 ordered ratios of distinct nonzero vectors match.

```js
console.log((()=>{
let checks=0, ratioChecks=0;
for(const [p,e,red] of [[2,6,67],[2,12,4179]]){
 const N=1<<e;
 function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&N)a^=red;}return c;}
 const powers=Array.from({length:N},(_,a)=>{let R=[];for(let i=0;i<e;i++){R.push(a);a=mul(a,a);}return R;});
 const V2=powers.map((_,i)=>i).filter(i=>i>1&&powers[i][2]===i),V3=powers.map((_,i)=>i).filter(i=>i>1&&powers[i][3]===i);
 const D=Array.from({length:e},(_,i)=>i+1).filter(i=>e%i===0);
 for(const u of V2)for(const v of V3){
   const X=[1,u,u^1],Y=[1,v,v^1],W=[1,u,u^1,v,v^1,u^v,u^v^1];
   for(const d of D){let sets=W.map(x=>W.filter(y=>mul(powers[y][d%e],x)===mul(y,powers[x][d%e])).sort((a,b)=>a-b));let got=[...new Set(sets.filter(A=>A.length===3).map(A=>A.join(",")))];const want=d%2===0&&d%3!==0?[X]:d%3===0&&d%2!==0?[Y]:[];
     const norm=want.map(A=>A.slice().sort((a,b)=>a-b).join(","));if(got.join(";")!==norm.join(";"))throw Error(JSON.stringify({e,u,v,d,got,norm}));checks++;
   }
   for(const x of W)for(const y of W)if(x!==y){let d=D.find(d=>mul(powers[x][d%e],y)===mul(x,powers[y][d%e]));let want=X.includes(x)&&X.includes(y)?2:Y.includes(x)&&Y.includes(y)?3:6;if(d!==want)throw Error("ratio");ratioChecks++;}
 }
}
return {checks,ratioChecks};
})());
```
