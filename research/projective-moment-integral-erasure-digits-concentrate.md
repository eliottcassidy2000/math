# Integral projective erasure budgets concentrate at the deepest digits

The [field erasure staircase](https://github.com/eliottcassidy2000/math/blob/e317c767bf818d76a63d8e370df7e8e04ec47666/research/ramanujan_projective_moment_erasures_closed_staircase.md) gives the minimum number D(k) of missing projective marks needed to conceal k field dimensions of a matrix field. With arbitrary per-point read precision over an integral ring, the cost of hiding several digits is **not** a new flag optimization: concentrate the omissions in as many complete deepest digits as possible, then use the field extremizer at the next digit.

Let O be an unramified p-adic integer ring with residue field of size q, or any DVR with that finite residue field; let R=O/(π^H). Let V have rank r≥2, retain one fixed primitive lift v per point of P^(r−1)(F_q), and read Av mod Rv at that point through a prefix of h_v digits (0≤h_v≤H). The unknown matrix A is taken modulo scalars. Charge one unit per erased digit of a **whole point**; the total cost is Σ_v(H−h_v). No basis is assumed protected. Put M=r²−1, N=(q^r−1)/(q−1), and D(0)=0. To leave at least q^K integral matrix classes compatible with a transcript, the exact minimum is
```
K=tM+k, 0≤k<M       cost = t N+D(k),       0≤K≤HM.
```
This holds for arbitrary fixed primitive lifts, not just lifts preserving a chosen coordinate flag. In rank three at q=3 there are 13 marks and M=8: hiding 11 digits of ambiguity costs exactly 22 missing point-digits, accomplished by erasing one whole top level and nine points at the next.

## Filter without changing the lifts

Normalize the (1,1) entry of A to zero by subtracting its scalar part. Work with the homogeneous kernel of the observations, since a compatible transcript is a coset. At digit ℓ, filter by matrices divisible by π^(ℓ−1). A leading matrix in this slice must fix every reduced point whose read precision is at least ℓ. This identifies each associated graded piece with a subspace of that field observer kernel; equality is not assumed. Let k_ℓ be the dimension of the actual graded piece. Then Σ k_ℓ is the base-q logarithm of the ambiguity, and the number of erased marks at digit ℓ is at least D(k_ℓ). This argument does not confuse comparing complete lifts with just reading their reduction.

## The compression inequality for the field staircase

Write S(k)=N−D(k) and N_e=(q^e−1)/(q−1). For x,y in [0,M], replacing (x,y) by (0,x+y) when x+y≤M, or by (M,x+y−M) when x+y≥M, never increases the total erasure cost.

For the first case, take x,y>0 (zero is immediate). We need S(x)+S(y)≤N+S(x+y). Each survivor count is at most N_(r−1)+1. For q≥3 their sum is ≤N. For q=2 the only possible excess over N is one, when both x and y equal 1; then S(2)≥1.

For the second case, write u=M−x, v=M−y, and F(z)=S(M−z). We need F(u)+F(v)≤F(u+v). Set e=floor((u+1)/r), f=floor((v+1)/r). The closed field formula says F(u)=N_e with one possible bonus, exactly when e≥1 and u=r(e+1)−2; likewise for v. If either e or f is zero, monotonicity suffices. Otherwise:
- At the smallest sum u+v=r(e+f)−2 neither has a bonus, and F(u+v)=N_(e+f−1)+1≥N_e+N_f by summing the geometric progression.
- At larger sums F(u+v)≥N_(e+f). This pays any one bonus, or both except potentially q=2 and e=f=1. In that exceptional case two bonuses give u+v=4r−4, which is at least 3r−1 if r≥3, so F(u+v)≥N_3. For r=2 the two-bonus case has u+v>M and is not in the overflow range.

Compress pairs repeatedly until all but at most one layer have 0 or M hidden dimensions. Thus ΣD(k_ℓ) is at least tN+D(k) when Σk_ℓ≥K, by monotonicity of the compressed price.

## Attainment and why primitive lifts do not matter

Erase the highest t digits at every point. If k>0, at the next highest digit use a field survivor set attaining D(k); read every point at every lower digit. Complete projective coverage at lower digits forces the normalized matrix to vanish there, by the field kernel and induction after division by π. At the one partial digit only residues of v matter. The field kernel of the chosen survivor set therefore lifts freely to that digit, and all higher t digits are completely free. This realizes the lower bound even when the different primitive lifts were chosen independently. A scalar/projective-field observation result, not a transfer to the Lean endpoint or a statement about actual angular identifiability in arbitrary rank.

## Exact finite checks

The replay checks the compression identity in ranks 2–9 and brute-forces the precision allocation and the actual matrices in rank two at p=2 and 3, H=2.

```js
(()=>{
const N=(q,e)=>(q**e-1)/(q-1);
function F(q,r,k){if(!k)return 0;const d=r-Math.floor(k/r),b=k%r;return N(q,r)-(b===0?N(q,d):N(q,d-1)+Number(b===1&&d>=2));}
for(let r=2;r<=9;r++)for(let q of [2,3,5,7]){const M=r*r-1,f=Array.from({length:M+1},(_,i)=>F(q,r,i));for(let a=0;a<=M;a++)for(let b=0;b<=M;b++){const s=a+b;if(f[a]+f[b]<Math.floor(s/M)*f[M]+f[s%M])throw Error([r,q,a,b]);}}
for(const p of [2,3]){
 const H=2,P=p**H,V=Array.from({length:p},(_,t)=>[1,t]).concat([[0,1]]),N=V.length;
 const best=Array(7).fill(Infinity);
 for(let k=0;k<3**N;k++){
  let s=k;const h=Array.from({length:N},()=>{const x=s%3;s=Math.floor(s/3);return x;});
  let count=0;
  for(let a=0;a<P;a++)for(let b=0;b<P;b++)for(let c=0;c<P;c++)
   if(V.every(([x,y],i)=>(x*(b*x+c*y)-y*a*y)%p**h[i]===0))count++;
  for(let K=0;K<=6;K++)if(count>=p**K)best[K]=Math.min(best[K],h.reduce((z,v)=>z+H-v,0));
 }
 for(let K=0;K<=6;K++)if(best[K]!==Math.floor(K/3)*N+F(p,2,K%3))throw Error([p,K,best]);
}
})()
```

Compare [mixed-precision point-packet cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/540f75b3db2c156e892ced00ca26686117f43169/sources/projective-moment-packet-fault-cuts.md) for a different fault model with a protected basis; the [marked forward angular visibility law](https://github.com/eliottcassidy2000/math/blob/9304b95a15bf64e48c3a12967169a1dfd522379f/research/scalar-angular-integral-forward-pair-visibility-all-depths.md) for the original distinction between a full and partial precision read; and [unique-fiber alternation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md) for the analogous discipline of retaining the actual compatible fiber rather than multiplying counts that have not been lifted.
