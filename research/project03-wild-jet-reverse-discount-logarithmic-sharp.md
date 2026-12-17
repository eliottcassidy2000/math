# The wild-jet reverse discount can lose logarithmically many digits

Starting from the [exact one-long-branch reverse formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/134a17c26dfb75a2f96502fed4ee0aae92c26ea9/sources/project03-exact-reverse-one-long-wild-jet.md), the possible saving is not bounded by a constant. Fix a residue characteristic p, a deficit a=v_p(d)−v_p(ℓ)≥1, and valuation factor ρ=v_R(p), in the marked local setting of that formula. Let H be the largest retained grade and M the common short-branch length. Write W(i)=ρ(ai+v_p(i!)). Then:

* The forward cost minus the reverse cost is at most ρ floor(log_p H) for H≥1.
* There are explicit ragged sizes H=p^t+B and M=B+1, with B proportional to t, for which the reverse cost is exactly **W(p^t)**. The discount is ρ(aB+v_p(B!))=ρ[t−O(log_p t)]. Thus the coefficient of log_p H in the upper bound is sharp.

One long branch and one short branch suffice (when the residue field admits the required distinct offset labels). The construction is local and gives no global comparison across primes.

## Upper bound at all lengths

The forward cost is W(H); the unit grade-zero label b=1 gives the top wild coefficient. If H≥M, use n=H,j=0 in the reverse formula. Its discount is ρ v_p binom(H−1,M−1), at most ρ floor(log_p H) by Kummer's carry count. If H<M, the two costs agree. No approximation to the reverse optimization is needed for this upper bound.

## A long borrow that survives every nearby displacement

Choose B≥1, B<p^t, with L=ceil(log_p(B+1)) and
```
aB+v_p(B!) < t−L.
```
Use H=p^t+B,M=B+1. On every spill write i=n−j and r=M−1−j=B−j. At i=p^t the binomial binom(i−1,r) is a unit because all t low digits of i−1 are p−1. This displacement is feasible (take n=p^t and j=0), so W(p^t) occurs. No smaller i and no low grade can cost more.

For i>p^t, write i=H−s with 0≤s<B. Since n=i+j≤H, j≤s, so r=B−j≥B−s. The upper binomial index is i−1=p^t+B−s−1. Its low L-digit value B−s−1 is strictly smaller than r, and the digits L,…,t−1 are zero. The subtraction of r must therefore borrow through at least t−L positions, irrespective of which input grade j was selected. The candidate reverse cost is at most W(H)−ρ(t−L), which is **less** than W(p^t) because
```
W(H)−W(p^t)=ρ(aB+v_p(B!)).
```
The identity follows from v_p(p^t+j)=v_p(j) for 1≤j≤B. This proves the claimed reverse maximum, rather than just discounting its top candidate.

For example, for large t take
```
B = floor((t−2 log_p(t+2)−3)/(a+1/(p−1))).
```
Legendre's formula makes the strict inequality hold, and aB+v_p(B!)=t−O(log_p t). Consequently there is no uniform O(1) wild-jet reverse discount, even in families with only one genuinely long branch.

## Finite replay of the optimizing part

```js
function v(n,p){let s=0;while(n&&n%p===0){s++;n/=p;}return s;}
function F(n,p){let s=0;while(n){n=Math.floor(n/p);s+=n;}return s;}
let checked=0;
for(const p of [2,3,5,7])for(const a of [1,2,3])
for(let t=3;t<=16;t++){
 const C=p**t;
 for(let B=1;B<=t;B++){
  let L=0,z=1;while(z<=B){z*=p;L++;}
  if(B>=C||a*B+F(B,p)>=t-L)continue;
  const w=n=>a*n+F(n,p);
  for(let s=0;s<B;s++)for(let j=0;j<=s;j++){
   const i=C+B-s,r=B-j;
   const carries=F(i-1,p)-F(r,p)-F(i-1-r,p);
   if(carries<t-L||w(i)-carries>=w(C))throw Error("borrow");
  }
  if(F(C-1,p)-F(B,p)-F(C-1-B,p)!==0)throw Error("unit");
  checked++;
 }
}
if(!checked)throw Error("empty replay");
```
The replay tests the finite Kummer optimization, not a new Lean build or an assertion about the source theorem's arithmetic hypotheses.
