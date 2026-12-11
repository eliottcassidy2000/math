# A sharp bias threshold for the Fibonacci lag-two channel capacity

2026-12-11. **PROVED for a biased-free-bit version of the finite channel.** This extends [Hadamard's fair Fibonacci capacity](hadamard_rule30_lag_two_zero_error_fibonacci_capacity_20261211.md). Keep the same allowed left outputs U for each right word V: at nonterminal t with V_t=1 require U_t=1−V_(t+1). Draw all free positions independently with probability p of a one. This is a defined channel, not a claim about the conditional law of an actual biased Rule 30 tape.

For every word length w≥3 and 0<p<1 its zero-error capacity is still log₂ F_(w+1). Its Shannon capacity equals that number **exactly when p≤p_***, where p_*≈0.6398699983 is the unique root in (1/2,1) of
```
f(p)=p log₂ p + (1−2p) log₂(1−p)=0.
```
The transition is independent of the word length. For w=1,2 no increase is possible, since the last output is independent and at most one other bit is read.

## Charge the information score rather than just the zero count

Let C(U) be the unique canonical word starting in one with isolated zeros, and let Q be the uniform mixture of its F_(w+1) disjoint canonical output laws. With q=1−p, define ψ(1)=p and ψ(0)=q. For any V and supported U, the excess log likelihood over log₂ F_(w+1) relative to Q is exactly
```
Σ_(t<w−1) (1[V_t=0]−1[C_t=0]) log₂ ψ(U_t).
```
The independent last free bit cancels. Each preterminal canonical zero at t+1 comes from C_t=1,U_t=1. Charge it to the original zero at t+1 if V_t=1, which is a zero by compatibility, and otherwise to the original zero at t. As in the fair proof the charges are injective: consecutive canonical drops are impossible.

A charge to the same site cancels its logarithms. A charge one site earlier changes log₂ p into log₂ p−log₂ ψ(U_(t+1)); all uncharged original zeros contribute nonpositive terms. For p≤1/2 the moved charge is nonpositive pointwise. For p≥1/2 group the moved charges by original zero sites t with C_t=1. Given the past determining C_t, U_t is a fresh Bernoulli(p) bit at such a site. If U_t=0 the original zero is uncharged and contributes log₂ q. If U_t=1 the contribution is at most log₂(p/q), whether it causes a preterminal charge or there is no usable next site. All remaining original zero sites have C_t=0; they either canceled at their own site or are uncharged and nonpositive. Thus each grouped site's expected contribution is at most q log₂ q+p log₂(p/q)=f(p). This does not use independence of C_t from future canonical states, only independence of the original free bit from its past. If f(p)≤0 all input-row divergences to Q are at most log₂ F_(w+1). Averaging and subtracting the nonnegative output divergence upper-bounds mutual information by this number, attained by the uniform canonical prior.

## A three-letter violation is sufficient

For V=011 followed by ones, only its first nonterminal output bit is free; all later nonterminal output bits are forced zero. If its first output is zero the likelihood ratio to its canonical row is q. If it is one, its canonical word has a zero at position 1, at which the original output is forced zero; the ratio is p/q. Hence its excess divergence is exactly f(p) for every w≥3. When f(p)>0, adding arbitrarily small prior mass on this word to the uniform canonical prior strictly raises mutual information: the first variation is the divergence of the new row to Q minus the original mutual information. The formula for f is strictly increasing above 1/2 (differentiate in natural logarithms), is negative at 1/2 and tends to infinity at 1. This gives the sharp threshold. For 0<p<1 the supports themselves are unchanged, so the zero-error packing number remains Fibonacci even above it.

## Finite replay

The script compares the grouped bound to exact finite output sums through eight sites and verifies the one-word excess.
```js
const canonical=(u,w)=>{let v=1,s=1;for(let i=0;i<w-1;i++){s=s?1-(u>>i&1):1;v|=s<<(i+1);}return v;};
function P(u,v,w,p){let x=1;for(let i=0;i<w;i++){
 const b=u>>i&1;if(i+1===w||!(v>>i&1))x*=b?p:1-p;
 else if(b===((v>>(i+1))&1))return 0;
}return x;}
for(let w=3;w<=8;w++)for(const p of [.15,.5,.6,.6398,.64,.7,.9]){
 let f=p*Math.log2(p)+(1-2*p)*Math.log2(1-p);
 for(let v=0;v<1<<w;v++){
  let e=0;for(let u=0;u<1<<w;u++){
   let t=P(u,v,w,p);if(t)e+=t*Math.log2(t/P(u,canonical(u,w),w,p));
  }
  if((p<=.5||f<=0)&&e>1e-10)throw Error([w,p,v,e]);
  if(v===(1<<w)-2&&Math.abs(e-f)>1e-10)throw Error([w,p,e,f]);
 }
}
```
