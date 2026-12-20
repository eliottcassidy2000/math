# Named after-span guard thinning has an exact inverse price

[Euler's pooled count counterexample](https://github.com/eliottcassidy2000/math/blob/716792d3ab1321876505af5b64ee08a55f2bd60b/research/euler-gilbreath-wheel-pooled-count-hidden-positive-correlation.md) shows that a CRT count law can forget the early phase. The full **named** distribution solves the exact inverse problem, but amplifies errors by an explicit sharp factor.

Fix M designated holes and any distribution μ of the subset A left by an early phase. In the after-span regime, draws are independent of A, hit each named hole with probability b_p, and hit at most one. Assume M b_p<1 for every draw. Let Kμ be the law of the final surviving subset. Write P_k=∏_p(1−kb_p). The event that a prescribed set S is still present at the end has probability P_|S| times its early inclusion probability. Thus the named law determines μ by division of every inclusion moment and Boolean Möbius inversion. The count law instead factors through the distribution of |A| (by exchangeability), and determines exactly that much: in factorial-moment coordinates it divides by the same P_k.

## Sharp recovery bound

Let T be a sum of independent exponentials of means b_p, and put L_a=E[(2 exp(T)−1)^a]. Then for all pairs of early laws,

    TV(μ,ν) ≤ (L_M+L_(M−1))/2 · TV(Kμ,Kν).

The constant is attained by some pair of probability laws, not merely by signed measures.

Proof: the inverse entry from final atom A to early atom B is zero unless B⊆A. For B⊆A, the inclusion/Möbius formula gives
```
K^−1(B,A) = Σ_(B⊆S⊆A) (−1)^(|S|−|B|)/P_|S|
           = E[exp(|B|T)(1−exp(T))^(|A|−|B|)].
```
Here the exponential transform is 1/P_k, finite for k≤M. The entry sign is the parity of |A|−|B|. Summing absolute values over B gives L_|A|. The TV operator norm on signed mass-zero vectors is half the maximum L1 distance between distinct columns: split the vector into its equal positive and negative masses and use convexity. Since L_a is nondecreasing and only one column has size M, this is at most (L_M+L_(M−1))/2. Take columns A equal to the whole board and A' missing exactly one hole. Their entries have opposite signs wherever supports overlap, achieving the sum. Finally perturb both sides of an interior early probability law by small multiples of the mass-zero inverse of e_A−e_A'. These are admissible probability laws and attain the ratio. This is a worst-case threshold over arbitrary early phase mixtures, not a lower bound for every restricted CRT family.

A finite expression is
```
L_a = Σ_(k=0)^a binom(a,k) 2^k (−1)^(a−k)/P_k.
```
On Euler's four holes, use only primes 19 and 23 after the span with protected 0. The exact expression gives an amplification of about **2.2135006634**, even though the full named law is still injective. Relative to exact real-valued probability data this is inversion, not a certificate from one observed prime tape.

### Matrix checks
~~~js
function replay() {
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function check(M,D){
const n=1<<M,inv=Array.from({length:n},()=>Array(n).fill(0)),K=Array.from({length:n},()=>Array(n).fill(0));
const P=k=>D.reduce((a,d)=>a*(1-k/d),1);
for(let A=0;A<n;A++) for(let B=A;;B=(B-1)&A){
 const q=A^B,b=pop(B);
 for(let U=q;;U=(U-1)&q){const s=(-1)**pop(U),k=b+pop(U);inv[B][A]+=s/P(k);K[B][A]+=s*P(k);if(!U)break;}
 if(!B)break;
}
let err=0,norm=0,ws=inv.map(()=>0);
for(let A=0;A<n;A++)for(let B=0;B<n;B++){
 let x=0,g=0;for(let U=0;U<n;U++){x+=K[B][U]*inv[U][A];g+=Math.abs(inv[U][A]-inv[U][B]);}
 err=Math.max(err,Math.abs(x-(A===B)));norm=Math.max(norm,g/2);ws[A]+=Math.abs(inv[B][A]);
}
if(err>1e-10||Math.abs(norm-(ws[n-1]+ws[n-2])/2)>1e-10)throw Error('inverse replay');
return [norm,err];}
return [[4,[18,22]],[5,[20,42,46]],[6,[40,42,46,52]]].map(([m,d])=>check(m,d));
}
console.log(replay());
~~~
