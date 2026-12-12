# Conditioning on Haar targets adds columns to the Smith law

**Dec 12, 2026.** Let G be a Haar m×n matrix over a complete discrete valuation ring O with residue field of size q and uniformizer π. Let d≥1 independent Haar columns be targets. In the integrally solvable dimensional range m≤n, **conditional on all d targets lying in im G, the image lattice has exactly the law of an unconditioned m×(n+d) Haar matrix**. In the overdetermined range m>n, condition on simultaneous solvability modulo π^h. The nonzero Smith exponent list then converges to that of an unconditioned n×(m+d) Haar matrix. The survival probability has a sharp leading constant and error as given below. This strengthens the [joint target survival count](https://app.slack.com/archives/C0CR5PHT4LR/p1797054220776719) and the [overdetermined exponent](https://github.com/eliottcassidy2000/math/commit/734ec18137be388d63aef5bad8032344688267bc) by identifying the actual conditioned Smith list.

## Finite likelihood by image module

For a submodule L of (O/π^h)^m, set v(L)=|L|/q^(mh), and let r(L)=dim_Fq(L/πL). Put
```
γ(N,r)=∏_(i=0)^(r−1)(1−q^(i−N)),
```
interpreted as zero for r>N. The probability that N Haar columns generate exactly L at depth h is
```
v(L)^N γ(N,r(L)).
```
All columns must fall in L. Conditional on that, their reductions in L/πL are independent uniform, and they generate exactly when they span this quotient. This follows by elementary Nakayama iteration in the finite module. In particular the unnormalized probability of image L for G and simultaneous success of the d targets is v(L)^(n+d)γ(n,r(L)). Relative to the unconditioned augmented image law, the likelihood weight is exactly γ(n,r(L))/γ(n+d,r(L)), then normalized over L. This gives a finite-depth formula even when r(L) varies. In particular one must not just add columns at finite depth without the likelihood factor.

## Integral full-row-rank case

When m≤n, the image is full rank almost surely. For any particular lattice L⊂O^m of finite index, the same generation calculation works, with r=m fixed and v(L) its Haar measure. Multiplying by v(L)^d gives γ(n,m)/γ(n+d,m) times the unconditioned (n+d)-column image probability. Summing gives the integral success probability, and dividing proves exact equality of the conditioned image laws. This agrees with the earlier product formula for the success probability itself. In particular the conclusion concerns all invariant factors jointly, not just the determinant valuation.

## Overdetermined case: use the transpose

Suppose m>n≥1. Write a₁,…,a_n for the finite Smith exponents of G, since its column rank is n almost surely. For given G the conditional probability that all targets pass depth h is
```
q^[−d(m−n)h] · q^[−d Σ_i min(a_i,h)].
```
The punctured prefactor q^[−dΣ min(a_i,h)] converges to v(im Gᵀ)^d. The transpose is an n×m Haar matrix of full row rank, so applying the integral result to it identifies the normalized limiting tilt: the exponents are distributed as those of an n×(m+d) Haar matrix. The unnormalized limit is
```
C=γ(m,n)/γ(m+d,n).
```
In fact the exact scale of the positive error in the success probability is
```
q^[d(m−n)h] Pr(all targets pass depth h)
   = C + Θ_(q,m,n,d)(q^[−(m−n+1+d)h]).
```
For the upper bound the weights differ only if a_max>h, and there the difference is at most q^(−dh). For a_max≥k there is a primitive vector in the left kernel of Gᵀ modulo π^k. There are O_q(q^((n−1)k)) primitive lines to try (primitive vectors up to unit multiplication), and each annihilates all m columns with probability q^(−mk). This supplies the remaining exponent. For the lower bound, take the first n−1 rows of Gᵀ independent modulo π, an event of fixed positive probability. Clear their unit block. Require all m−n+1 remaining entries in the last row to vanish modulo π^(h+1); the conditional cost is exactly q^[−(m−n+1)(h+1)]. On this event the first n−1 exponents vanish and the remaining one is at least h+1, so the two weights differ by at least (1−q^−d)q^−dh. The same upper bound on unnormalized weight difference also gives total variation convergence of the conditioned exponent law at rate O(q^[−(m−n+1+d)h]).

All statements concern Haar linear charts, not the sign palette or a global shtuka.

## Exact replay

Enumerate the actual image modules of one and two columns in six finite charts and verify the finite likelihood ratio as an integer identity:
```js
function exp(q,k){return BigInt(q)**BigInt(k);}
function G(q,n,r){let a=1n,b=1n;for(let j=0;j<r;j++){a*=exp(q,n)-exp(q,j);b*=exp(q,n);}return [a,b];}
function count(q,h,m){
 const N=q**h,Q=N**m;let changed=0;
 const dig=x=>Array.from({length:m},(_,j)=>Math.floor(x/N**j)%N);
 const add=(x,y)=>dig(x).reduce((s,a,j)=>s+((a+dig(y)[j])%N)*N**j,0);
 const mul=(x,r)=>dig(x).reduce((s,a,j)=>s+(a*r%N)*N**j,0);
 const S=Array.from({length:Q},(_,u)=>Array.from({length:N},(_,i)=>mul(u,i)));
 const key=L=>[...L].sort((x,y)=>x-y).join(',');
 const singles=new Map(),doubles=new Map();
 for(let u=0;u<Q;u++){
  const L=new Set(S[u]),k=key(L);
  singles.set(k,(singles.get(k)||0)+1);
  for(let v=0;v<Q;v++){
   const M=new Set();for(const x of S[u])for(const y of S[v])M.add(add(x,y));
   const z=key(M);doubles.set(z,(doubles.get(z)||0)+1);
  }
 }
 for(const [k,a] of doubles){
  const L=k.split(',').map(Number),P=new Set(L.map(x=>mul(x,q)));
  const r=Math.round(Math.log(L.length/P.size)/Math.log(q));
  const [g1,b1]=G(q,1,r),[g2,b2]=G(q,2,r);
  const b=singles.get(k)||0;
  if(BigInt(b*L.length)*g2*b1!==BigInt(a)*g1*b2)throw Error([q,h,m,k]);
  changed++;
 }
 return changed;
}
let checks=0;
for(const [q,h,m] of [[2,1,2],[2,2,2],[2,3,2],[3,1,2],[3,2,2],[2,4,1]])checks+=count(q,h,m);
console.log({checks});
```
