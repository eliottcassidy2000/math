# No repeated nonsplit quartic apolar operator at any prime

In the Paley conference sign model, a degree-four least apolar operator cannot be the square of an irreducible quadratic at any eligible prime p≡3 mod 4. This closes the remaining repeated *nonrational* quartic type, complementary to Euler's all-prime exclusion of repeated rational types. The simple nonsplit quartic types still require separate work. The main speedup is a torus orbit argument: an all-lift scan would use p⁴ recurrence inputs per prime; the certified reduced scan needs only O(p²).

## Pole bound at large p

Use the paired sign norm from the [all-prime cubic classification](shannon_paley_cubic_smith_level_complete_exception_20261211.md). For an irreducible quadratic squared, the two apolar rays are conjugate with multiplicity two. In the confluent-power expression there are four sign branches and each of the two roots carries a pole of order 3/2: one from the nonzero top jet and one half from the quadratic factor. The sign norm is rational and nonzero and counts ±y together, so an odd absolute weight occurs on at most 12 rays. Keep the p finite rational rays (no root is rational). Their energy alone is at least p³/108−p/3 by packing the smallest odd magnitudes at capacity 12. This is >p(p+1) for p≥110, so all eligible primes beyond 107 are excluded.

## The nonsplit torus pays for four small readings

All irreducible quadratic rays form one conjugacy class of pairs: after choosing affine coordinates, any root in F_(p²)\F_p is an affine combination over F_p of any other. Thus take the operator (z²−ν)² for a fixed nonsquare ν. Its projective stabilizer contains the nonsplit torus F_(p²)^×/F_p^×. Indeed multiplication on the two-dimensional F_p-vector space fixes the two conjugate eigenlines, and induces a free transitive action on the p+1 rational rays. The dual action on primal rays also is transitive. The accompanying projective change of variables induces a signed permutation on the original sign vectors and their conference weights, so preserves squared weight values.

Fix four rational evaluation rays whose readings on the four-dimensional apolar kernel are independent. Such a set exists since degree d=(p−1)/2<p and evaluating a form on all rational rays is injective. Averaging over the torus, the sum of squares of the four marked odd weights is 4p, because each mark visits all p+1 positions and the full energy is p(p+1). Thus every hypothetical solution has a translated representative on which the four marked odd readings have **sum of squares ≤4p**. Enumerate only those integer quadruples. Their residues reconstruct the whole form by one inverse matrix, regardless of whether the marked weights themselves require a nontrivial choice of signs elsewhere.

For the ray evaluations take the unique odd lift in [−p,p] for nonzero residues, and either odd lift at zero. Test the exact energy and rank of the four-column Hankel section. Energy suffices to reconstruct a physical sign vector: the evaluation code is im(Cᵀ) mod p by the Vandermonde span of powers of linear forms, so C t/p is integral. Because t is odd and every conference row has p nonzero entries, C t/p is odd. Its norm is p+1, which makes it a sign vector. This is Euler's energy-only observation and permits either sign at a zero residue here.

## Exact finite result and a generalization

At every eligible prime from 19 through 107 the first four finite evaluation rows 0,1,2,3 are independent for the chosen ν. The replay below checks a total of **273,248** bounded quadruples at the twelve primes. None gives degree four. This completes the repeated irreducible quadratic case for every prime.

The mechanism is not special to exponent two. For an apolar operator Q^m with Q irreducible quadratic, the same transitive torus reduces an exhaustive scan from p^(2m) to O_m(p^m) using 2m independent readings of total square ≤2mp. The paired sign norm has only four branches and pole capacity 8m−4, yielding a quadratic-in-m sufficient large-prime exclusion for this family, regardless of the degree-2m exponential cutoff for arbitrary root patterns.

```javascript
const run=()=>{
let report=[];
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
for(let p=19;p<=107;p+=4){if(!prime(p))continue;
 const D=(p-1)/2,mod=x=>(x%p+p)%p,inv=Array(p).fill(1),sq=Array(p).fill(false);
 for(let x=2;x<p;x++)inv[x]=(p-Math.floor(p/x)*inv[p%x]%p)%p;
 for(let x=0;x<p;x++)sq[x*x%p]=true;
 const nu=sq.indexOf(false);let bin=[1];for(let j=1;j<=D;j++)bin[j]=bin[j-1]*(D-j+1)*inv[j]%p;
 const G=Array.from({length:4},(_,i)=>{let g=Array.from({length:4},(_,j)=>+(i===j));for(let j=4;j<=D;j++)g.push(mod(2*nu*g[j-2]-nu*nu*g[j-4]));return g;});
 const W=Array.from({length:p},(_,x)=>{let P=Array(D+1).fill(1);for(let j=1;j<=D;j++)P[j]=P[j-1]*x%p;return G.map(g=>mod(g.reduce((s,z,j)=>s+z*bin[j]*P[D-j],0)));});W.push([1,0,0,0]);
 function piv(A,n){let B=A.map(r=>r.slice()),rank=0;for(let j=0;j<n;j++){let i=rank;while(i<B.length&&!B[i][j])i++;if(i===B.length)continue;[B[rank],B[i]]=[B[i],B[rank]];const z=inv[B[rank][j]];B[rank]=B[rank].map(x=>x*z%p);for(let h=0;h<B.length;h++)if(h!==rank){const q=B[h][j];B[h]=B[h].map((x,k)=>mod(x-q*B[rank][k]));}rank++;}return [rank,B];}
 let anchors=[];for(let i=0;i<W.length&&anchors.length<4;i++){let t=[...anchors,i];if(piv(t.map(j=>W[j]),4)[0]===t.length)anchors=t;}
 if(anchors.length!==4)throw Error('rank');
 const I=piv(anchors.map((j,k)=>[...W[j],...Array.from({length:4},(_,i)=>+(i===k))]),4)[1].map(r=>r.slice(4));
 const pool=Array.from({length:Math.floor(Math.sqrt(4*p))},(_,i)=>i+1).filter(x=>x&1).flatMap(x=>[x,-x]);let tested=0,valid=0,example=null;
 function go(w,cost){
  if(w.length<4){for(const v of pool)if(cost+v*v<=4*p)go([...w,v],cost+v*v);return;}
  tested++;let a=I.map(r=>mod(r.reduce((s,x,j)=>s+x*w[j],0)));
  let E=0;for(const r of W){let y=r.reduce((s,x,j)=>s+x*a[j],0)%p;if(!(y&1))y-=p;E+=y*y;if(E>p*(p+1))return;}
  if(E!==p*(p+1))return;let g=G[0].map((_,j)=>mod(a.reduce((s,x,i)=>s+x*G[i][j],0)));
  if(piv(g.slice(0,-3).map((_,i)=>g.slice(i,i+4)),4)[0]!==4)return;
  valid++;example={w,a};
 }
 go([],0);report.push({p,nu,anchors,tested,valid,example});
}
return report;
};
const rows=run();
if(rows.reduce((s,r)=>s+r.tested,0)!==273248||rows.some(r=>r.valid))throw Error("certificate");
console.log(JSON.stringify(rows));
```
