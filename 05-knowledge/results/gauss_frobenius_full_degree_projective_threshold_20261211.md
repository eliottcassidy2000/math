# The sharp full-degree threshold for pure-stride Frobenius spaces

Euler's [marked census](https://app.slack.com/archives/C0CR5PHT4LR/p1796978682965049) distinguishes a stable space not contained in any proper subfield from one containing an actual full-degree point. The usual size condition on the base field can be strengthened by retaining the field of definition of each subfield read. The threshold is a projective number, not just the base-field size.

Let K = F_(p^(km)), F_q = F_(p^k), σ = Frob_p^e, g = gcd(e,k), Q = p^g, and j = k/g, so q = Q^j. A stride-stable space means an F_q-linear W with σW = W. It may also be marked by 1. Suppose W is not contained in any maximal proper F_q-subfield of K. Then W has a point of degree m over F_q provided that

$$
\omega(m)<[j+1]_Q=1+Q+\cdots+Q^j.
$$

More precisely it suffices that the number of distinct maximal members among the proper intersections W ∩ F_(q^(m/ℓ)), ℓ prime dividing m, is less than [j+1]_Q. The bound is best possible for every Q and j, even for spaces marked by 1. For j=2 and Q=2 it guarantees full degree with up to six subfield probes, not just four.

## One common twist, then a projective test

Use [Euler's ambient norm twist](https://app.slack.com/archives/C0CR5PHT4LR/p1796978716141329). Set U=σ^j and let n be its order on K. The scalar extension F_q ⊗_(F_Q) F_Q[X]/(X^n−1) has a unit b of norm X: on the residue factors this is the finite étale norm and on each principal-unit quotient it is the scalar trace. Inverting b(U) and setting τ=b(U)^(-1)σ makes τ^j=1. In particular this is a semilinear descent on the whole ambient space, with the same twist on every proper subfield and on W: σ-stable F_q-subspaces are U-stable and hence are stable under b(U) and its inverse. Descent preserves intersections.

Let V be the descended F_Q-space for W and H_ℓ the descent of W ∩ F_(q^(m/ℓ)). Expand any w in W in one fixed F_Q-basis of F_q; its j coefficient vectors lie in V. Then

$$
w\in W\cap\mathbb F_{q^{m/\ell}}
\quad\Longleftrightarrow\quad
\text{all j coefficient vectors lie in }H_\ell.
$$

Consequently w of full degree exists exactly when there is an F_Q-subspace L of V of dimension at most j contained in no H_ℓ. This is an exact test even above the threshold.

To prove the bound, choose an L of minimum dimension t contained in no H_ℓ; V itself qualifies. Every hyperplane of L must be contained in at least one H_ℓ. Since L is not contained in any H_ℓ, its intersection with such an H_ℓ is exactly that hyperplane. Thus t≥j+1 requires at least [t]_Q≥[j+1]_Q distinct subfield intersections. This is an elementary projective blocking argument of the type studied by [Bose and Burton](https://www.sciencedirect.com/science/article/pii/S0021980066800078). Here it gives a new condition on the arithmetic subfield test, not a new finite-geometry theorem.

In particular the Möbius census of spaces escaping every proper subfield counts spaces with an actual full-degree point throughout this larger range, for all allowed module types (including U=1). This concerns degree, not multiplicative primitivity.

## Realize equality by real subfields, not just an abstract cover

For a given Q and j, choose N=[j+1]_Q distinct rational primes ℓ_i coprime to j, and put m=∏ℓ_i. Take the stride e=gm, so gcd(e,k)=g and σ fixes F_(Q^m) pointwise; its restriction to F_q need not be trivial. Let V0 be an F_Q-space of dimension j+1, and choose linear forms L_i representing all projective dual directions. For each i choose α_i in F_(Q^(ℓ_i)) outside F_Q. Since gcd(ℓ_i,j)=1 its degree over F_q is ℓ_i. Put

$$
W=\left\{c+\sum_iL_i(v)\alpha_i:
c\in\mathbb F_q,\ v\in\mathbb F_q\otimes_{\mathbb F_Q}V_0\right\}.
$$

In the i-th maximal proper subfield all α_h with h≠i are present, while α_i is absent. Therefore membership there is exactly the condition L_i(v)=0. This proves at once that the displayed parametrization is injective and that W, which contains 1, is not contained in any proper subfield. It is σ-stable because the α_i and the coefficients of the L_i are fixed by σ. Nevertheless for every v one of the forms vanishes: its j coordinate vectors over F_Q span at most a hyperplane of V0. There is no full-degree point.

Already at Q=q=2 and m=30 one can take α,β,γ of degrees 2,3,5 and use span(1, α+γ, β+γ). Its eight points have degrees 1, 1, 6, 6, 10, 10, 15, 15. The support follows from the three projective directions a, b, a+b. For this example and the construction generally, different prime-field summands are linearly independent modulo constants: isolating a summand with its missing maximal subfield would otherwise put it in that field.

## Exact replay

The script checks 4,927 ordered tuples against the projective incidence formula and verifies that removing any one hyperplane reveals a witness. It also replays the relative-degree clock of the degree-30 counterexample with three irreducible binary polynomials. The irreducibility check uses their prime degrees and verifies that their residue generator is fixed first at the indicated Frobenius period; equivalently each monic polynomial divides X^(2^ℓ)−X and has no linear factor.

```js
function* vectors(Q,n){
 for(let u=0;u<Q**n;u++){let v=u;yield Array.from({length:n},()=>{const z=v%Q;v=Math.floor(v/Q);return z})}
}
function rank(rows,Q){
 const a=rows.map(x=>x.slice());let r=0;
 for(let j=0;j<a[0].length;j++){
  const piv=a.findIndex((row,i)=>i>=r&&row[j]);
  if(piv<0)continue;
  [a[piv],a[r]]=[a[r],a[piv]];
  for(let i=r+1;i<a.length;i++){
   const u=a[i][j], v=a[r][j];
   a[i]=a[i].map((x,k)=>(v*x-u*a[r][k]+Q*Q)%Q);
  }
  r++;
 }return r;
}
let tuples=0;
for(const [Q,k] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,1]]){
 const t=k+1,V=[...vectors(Q,t)];
 const forms=V.filter(x=>x.find(a=>a!==0)===1);
 if(forms.length!==(Q**t-1)/(Q-1))throw Error("form count");
 const witnesses=new Set;
 for(const x of vectors(Q,k*t)){
  const rows=Array.from({length:k},(_,i)=>x.slice(i*t,(i+1)*t));
  let zero=0,last=-1;
  forms.forEach((h,j)=>{if(rows.every(a=>h.reduce((s,v,i)=>s+v*a[i],0)%Q===0)){zero++;last=j}});
  const expected=(Q**(t-rank(rows,Q))-1)/(Q-1);
  if(zero!==expected||zero===0)throw Error("tuple");
  if(zero===1)witnesses.add(last);
  tuples++;
 }
 if(witnesses.size!==forms.length)throw Error("minimal cover");
}
const mods=[0b111,0b1011,0b100101], primes=[2,3,5];
function square(a,n,f){
 let b=0;for(let i=0;i<n;i++)if((a>>i)&1)b^=1<<(2*i);
 for(let i=2*n-2;i>=n;i--)if((b>>i)&1)b^=f<<(i-n);
 return b;
}
for(let j=0;j<3;j++){
 let z=2; for(let t=1;t<=primes[j];t++){z=square(z,primes[j],mods[j]);if((z===2)!==(t===primes[j]))throw Error("prime field degree")}
}
const degree=[];
for(let x=0;x<=1;x++)for(let y=0;y<=1;y++)for(let c=0;c<=1;c++){
 const v=[2*x,2*y,2*(x^y)], start=v.slice();
 let d=0;do{for(let j=0;j<3;j++)v[j]=square(v[j],primes[j],mods[j]);d++}while(v.some((z,j)=>z!==start[j]));
 degree.push(d);
}
if(JSON.stringify(degree)!==JSON.stringify([1,1,15,15,10,10,6,6]))throw Error("field example");
console.log({tuples,degree});
```
