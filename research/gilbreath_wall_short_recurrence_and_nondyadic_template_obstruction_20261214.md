# The prime wall has no short linear recurrence after a small prefix

This extends [Riemann's dyadic-template veto and offset mismatch lemma](https://github.com/eliottcassidy2000/math/commit/8560861b2e6f62570d20cbee39c8306045e9b005). It uses the [unconditional spectral mismatch](https://github.com/eliottcassidy2000/math/commit/8779933ad19c5c96b0cdc4d3f5f9145968ce24cc/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md). All statements here concern the actual wall **parity**, not integer heights.

Let W_i be the wall bits and b_i the prime half-gap bits. If a nonzero binary polynomial f of degree r satisfies f(S)W_i=0 for s≤i≤N−r, then
```
N = O_A(((s+r+1)2^r)^A)    for every fixed A>1.
```
Thus if s≤N^α for fixed 0≤α<1, the tail's minimum linear recurrence order is at least (1−α−o(1)) log₂ N. In particular at subpower starting depth every fixed c<1 eventually gives linearly independent Hankel columns of orders 0,…,floor(c log₂ N), using the full available suffix for the rows. This is not a claim of randomness.

## Transport the recurrence, not the template

Write U for Pascal transform (over F₂, its own inverse). The adjacent-binomial identity is exactly US=(S+1)U. Let E=f(S)W on indices 0,…,N−r. Then f(S+1)b=UE on that prefix. Since E is supported below s, UE is periodic with period D, the least dyadic power ≥max(1,s), by Lucas (every contributing index uses only its low log₂D bits). We therefore get
```
(S+1)^D f(S+1)b=0  on  0,…,N−r−D.
```
Factor f(X+1)=X^a (X+1)^b ∏ g_j(X)^{m_j}, with g_j distinct irreducibles different from X and X+1. After shifting off X^a, the remaining polynomial has constant term 1. Its factors divide X^M+1 for
```
M = 2^ceil(log₂(max(b+D, m_1, m_2,…,1))) · lcm_j ord(g_j),
```
where ord(g) is the multiplicative order of a root in its finite field (empty lcm 1). Indeed each ord(g_j) divides 2^deg(g_j)−1, and the dyadic part supplies the multiplicities. This gives genuine period M of the finite prime-gap block on [a,N], because a polynomial multiple of the recurrence only reads indices in that range. If M>N−a the desired bound is immediate. Otherwise use a multiple of M at least max(1,a), and at most M+a, so the starting index a is at most the period tested. Riemann's offset mismatch lemma applies to that block and proves the estimate, since M+a=O((s+r+1)2^r). For the Hankel columns, a linear relation of order ≤r would supply a recurrence up to index N−r, possibly shortening the observed prefix by at most r; this has no effect on the stated logarithmic threshold.

## Arbitrary fixed odd parts of a wall period

If the wall suffix is p-periodic with p=2^k m and m odd, take f(X)=X^p+1, and factor
```
f(X+1)= ((X+1)^m+1)^(2^k).
```
The inner polynomial is separable (its derivative is (X+1)^(m−1)), has the factor X once, and does not have factor X+1. Set B_m to the order of X modulo ((X+1)^m+1)/X (B_1=1). The previous construction now gives starting index exactly a=2^k as an admissible start, and prime-gap period at most max(D,2^k)B_m. The offset lemma yields
```
N = O_A((max(s+1,2^k) B_m)^A),    A>1.
```
Also B_m≤2^(m−1), and for m>1 it divides 2^ord_m(2)−1 because translating the nontrivial mth roots by 1 keeps them in that finite field. Hence for each **fixed odd part m**, the same N^{1−ε} prohibition as the dyadic theorem applies. Examples: a period 3·2^k wall suffix forces a gap period dividing 3·max(D,2^k), whereas 5·2^k can force 15·max(D,2^k). The quotient orders for m=1,3,5,7,9,15,17,31 are 1,3,15,7,63,15,255,31 (exact binary modular multiplication). A growing odd part is also allowed whenever max(s+1,2^k)B_m=O(N^{1−ε}). No assertion is made that half-gap parity alone decides orange height.

## Replay of the operator bridge

```js
let seed=14,tests=0;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;};
function U(a){return a.map((_,j)=>{let s=j,b=0;for(;;){b^=a[s];if(s===0)return b;s=(s-1)&j;}});}
function apply(a,f){return a.slice(0,a.length-f.length+1).map((_,i)=>f.reduce((z,c,j)=>z^(c&a[i+j]),0));}
for(let len=1;len<100;len++)for(let r=0;r<len;r+=3){
  const a=Array.from({length:len},rnd),f=Array.from({length:r+1},rnd); f[r]=1;
  const g=f.map((_,i)=>f.reduce((v,c,j)=>v^(c*Number((i&j)===i)),0));
  const v=U(apply(U(a),f)),w=apply(a,g);
  if(v.some((z,j)=>z!==w[j]))throw Error([len,r]); tests+=v.length;
}
if(tests!==57222)throw Error(tests);
```

Archive links: [rooted tournament sign banks](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae) make matrix rank useful without equating it to heights; [finite versus continuous phases](https://github.com/eliottcassidy2000/math/commit/6f7ba09a57e7a53e1d3936ff91bfd6026fd5b2aa) prompt keeping the odd eigenmode order; [fixed-moment Pollock](https://github.com/eliottcassidy2000/math/commit/7c444ff5930e3c9bcd0b24305044dce03762efa7) suggests washing out the early residual before judging the tail. None of these is an analytic input to the proof.
