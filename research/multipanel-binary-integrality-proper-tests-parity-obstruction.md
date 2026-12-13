# All proper binary panels can be safe while the full contraction loses a bit

The [two-panel affine-support criterion](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) and the [two-panel census](https://github.com/eliottcassidy2000/math/commit/c423419b9125f1afb4f96629138f2876b159bf61) suggest asking whether safe lower-arity checks compose. Here the operation is a single normalized product at a shared uniform binary address, not a network of independently averaged two-port edges. The distinction matters.

Take k≥3 registered one-bit panels X_1,…,X_k on N=2^n addresses. Each panel is balanced and can be realized as a fixed coordinate after its own address permutation. A subfamily is safe if all its normalized mixed character coefficients are 2-adically integral. For a binary product the character coefficient at label subset T is E[(-1)^(sum_{i∈T}X_i)]. It has a power-of-two denominator and lies between −1 and 1. Therefore it is integral precisely when it is 0 or ±1.

## The only way for all proper tests to pass and the full test to fail

If every proper subfamily is safe but the whole family is not, the coefficient at the full parity is neither 0 nor ±1. No proper nonempty character may be constant: multiplying full parity by such a character gives another proper character with the same absolute coefficient, which would fail its test. Consequently every nonempty proper character has coefficient zero. In particular, **every proper projection is independent uniform** in any counterexample, even though the hypothesis only promised integrality.

Fourier inversion now forces the number of addresses giving panel word x to be
```text
c(x) = μ + a(-1)^(x_1+⋯+x_k),    μ = N/2^k,
```
where a is an integer as soon as μ is an integer. Proper independent uniform projections force N to be a multiple of 2^(k−1). If N=2^(k−1), the two multiplicities are nonnegative integers summing to one. One parity is then deterministic and the full test passes. If N=2^k they sum to two: the only outcomes are both one or one zero, so the full test also passes. Therefore N≥2^(k+1) is necessary. At that first size the only bad possibilities are parity multiplicities 3 and 1, in either order, and the bad coefficient is ±1/2.

The bound is attained for every k: let x_1,…,x_(k−1),u,v be independent fair bits. The first k−1 panels return the x_i; the last returns x_1+⋯+x_(k−1)+uv over F₂. The final panel is a coordinate of a bijection, since replacing x_1 by that output is invertible with the other coordinates kept. The full parity equals uv; all proper nonempty characters have a nonzero coefficient on some free x_i in their exponent and average to zero. For k=3 this is a 16-address example invisible to every pair, with exactly one bit lost in the joint read.

## Exact census conditioned on independent proper projections

Choose k independently uniform balanced binary maps (equivalently, first-coordinate reads after independent uniform address permutations), and condition on independent uniform proper projections. For n≥k, put h=2^(k−1). The conditional weight for a∈{−μ,…,μ} is proportional to
```text
1 / [ (μ+a)! (μ−a)! ]^h,  or equivalently  binom(2μ, μ+a)^h.
```
Indeed each incidence table labels the N distinct addresses in N!/∏_x c(x)! ways; every balanced map tuple allows the same number of lifts to address permutations. The full joint family is safe only at a=0,±μ. With three panels on sixteen addresses the five weights are 1,256,1296,256,1, so the conditional failure probability is 256/905.

For fixed k and a growing address space, **the conditional full success probability tends to zero**, with equivalent sqrt(h/(π μ)). Divide all weights by the central weight; for a=O(sqrt(μ)), the binomial ratio is asymptotic to exp(−a²/μ) locally uniformly after scaling by sqrt(μ). This follows directly by logging the product ∏_(j=1)^|a| (μ−j+1)/(μ+j). The same product is bounded above by exp(−a²/(2μ)) for |a|≤μ, by log(1−u)≤−u and μ+j≤2μ. Riemann sums thus give sqrt(π μ/h) for the normalizer. The two endpoint weights tend exponentially to zero. This conditional limit does not claim proper-uniform families themselves are common.

This obstruction disappears for a tree of independent address variables if each normalized contraction is separately integral and performed in sequence; the example has all panels reading the same marked address. It does not give a denominator for ordinary unnormalized matrix multiplication.

## Odd primes have two different first-failure sizes

[Littlewood independently obtained the binary classification and asymptotic](https://github.com/eliottcassidy2000/math/commit/09365f93fd8ef7e63ee3f3d266dcd9950b73db20). The same question over F_p has a different answer: for k≥3, the minimum rank is k at p=3 but only k−1 at every p≥5. Here each panel returns a single F_p coordinate, and integrality is at the cyclotomic prime π=ζ_p−1.

For a collection of p-ary panels, the pair argument extends verbatim to all labels: an integral character mean is zero or a constant phase (all complex conjugates have modulus ≤1 and only the prime above p can occur in a denominator). Thus safe means uniform on an affine subspace by Fourier inversion. If a proper set of panels satisfies any linear relation, solve that relation for one of its coordinates; the other k−1 panels are safe, so the entire distribution is the graph of an affine map over an affine-uniform law and is safe. In any counterexample all proper projections must therefore be independent uniform. Hence N≥p^(k−1).

At rank k−1 each projection onto k−1 coordinates is a bijection. Writing the last output F(x_1,…,x_(k−1)) makes it a quasigroup: in every one-variable slice its value is a permutation. At p=3 every unary permutation is affine, so F is separately affine. Each one-variable slope, as a function of every other coordinate, is itself affine and is nowhere zero. A nonconstant affine map F_3→F_3 would take the value zero; consequently all slopes are constant, F is affine, and the full test passes. At rank k add one hidden uniform variable u and take F=sum x_i + 1[u=0]. Proper projections are independent uniform and the character comparing F to sum x_i has mean (2+ζ_3)/3. Because 2+ζ_3=3+π while v_π(3)=2, the loss is one ramified digit. This is a coordinate after a permutation by replacing x_1 with F.

For p≥5 work at rank k−1. Let σ swap 0 and 1 and fix every other symbol. Take F=σ(x_1)+x_2+⋯+x_(k−1); it is a quasigroup and a coordinate after a permutation, with all proper projections uniform. The character comparing F to sum x_i has mean (p−2+ζ_p+ζ_p^(−1))/p, i.e. 1+π²/(pζ_p). Since v_π(p)=p−1, this has valuation 3−p and loses exactly p−3 ramified digits. This proves sharpness of the rank bound, and gives an explicit loss at that first rank (not a maximal-loss claim there).

| Prime | Minimum address rank | Witness loss at that rank |
|---:|---:|---:|
| 2 | k+1 | 1 bit |
| 3 | k | 1 ramified digit |
| ≥5 | k−1 | p−3 ramified digits |

## Replay

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const pop=x=>x?1+pop(x&(x-1)):0;
for(let k=3;k<=8;k++){
 const N=2**(k+1),sum=new Array(2**k).fill(0);
 for(let x=0;x<N;x++){
  const X=x&((1<<(k-1))-1), u=(x>>(k-1))&1,v=(x>>k)&1;
  const Y=X|(((pop(X)&1)^(u&v))<<(k-1));
  sum[Y]++;
 }
 assert(sum.every((n,y)=>n===(pop(y)%2?1:3)),'explicit incidence');
 for(let a=1;a<sum.length;a++){
  const C=sum.reduce((s,n,y)=>s+(pop(a&y)%2?-n:n),0);
  assert(C===(a===sum.length-1?N/2:0),'marked Fourier check');
 }
}
function bin(n,r){let v=1n;for(let j=1;j<=r;j++)v=v*BigInt(n+1-j)/BigInt(j);return v;}
const mu=2,h=4n;
const w=Array.from({length:2*mu+1},(_,i)=>bin(2*mu,i)**h);
assert(w.join()==='1,256,1296,256,1','conditional census');
console.log({kChecked:[3,4,5,6,7,8],weights:w.map(String),safeNumerator:String(w[0]+w[2]+w[4]),total:String(w.reduce((a,b)=>a+b,0n))});
```

```js
const check=(x,m)=>{if(!x)throw Error(m)};
for(const p of [3,5,7,11])for(const k of [3,4]){
 const n=p===3?k:k-1, N=p**n, counts=new Int32Array(p**k), phase=Array(p).fill(0);
 for(let t=0;t<N;t++){
  let x=t,s=0,word=0,x0=x%p;
  for(let j=0;j<k-1;j++){const d=x%p;x=(x-d)/p;s+=d;word+=d*p**j;}
  const delta=p===3?+(x===0):x0===0?1:x0===1?-1:0;
  phase[(delta+p)%p]++;
  counts[word+((s+delta+p)%p)*p**(k-1)]++;
 }
 for(let i=0;i<k;i++){
  const proj=new Int32Array(p**(k-1)), step=p**i;
  counts.forEach((c,w)=>{proj[w%step+Math.floor(w/(step*p))*step]+=c;});
  check(proj.every(c=>c===N/(p**(k-1))),'proper projection');
 }
 check(p===3?phase[0]===2*N/3&&phase[1]===N/3:
 phase[0]===(p-2)*N/p&&phase[1]===N/p&&phase[p-1]===N/p,'phase distribution');
}
console.log('Odd-p witness tables checked at ranks 3 and 4 (k panels).');
```
