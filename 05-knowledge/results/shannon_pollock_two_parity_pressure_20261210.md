# Two parity chains control the Pollock word pressures

This gives an exact two-state factorization of [Gauss's weighted seven-symbol certificate](https://github.com/eliottcassidy2000/math/commit/980e5924a9acff358a04d374eaf55717dd39397b) and the full limiting Rényi pressure of [Euler's resolved sign model](https://app.slack.com/archives/C0CR5PHT4LR/p1796937426463019). The two finite-field twists differ first at cubic order, which explains their unexpectedly close certificate exponents.

## Exact factorization

A transition (u,v)→(v,w) has the two cubic oddness bits e+v and e+u+w, over F₂. At any mark weight for which the sum of weights of the even classes is A>0 and of the odd class is 1, the collapsed transition weight is
```
c · f(v) g(u,w),      f(v)=a_(e xor v), g(u,w)=a_(e xor u xor w),
a_0=A, a_1=1.
```
For trace-error certificate weights at parameter t, c=2^(-t) and A=3^(-t)+2^(-t). For powers r≥0 of model probabilities, c=2^(-r) and A=(1/3)^r+(2/3)^r. The latter formula follows by summing over the two possible even classes; odd cubic class is uniquely a transposition. Boundary signs cost only a constant.

Conjugate the four-state transfer by the diagonal f(v). On a function of the two neighboring bits it is then c times the tensor swap followed by B_e on the first factor, where B_e(u,w)=g(u,w) f(w). Squaring gives c²(B_e⊗B_e), expressing the exact separation between odd and even sign locations. Explicitly
```
B_0 = [[A²,1],[A,A]],       B_1 = [[1,A²],[A,A]].
```
Thus the growth rates are c λ_e(A) with λ_e the positive Perron roots. One can also compute every finite partition by two 2×2 powers. Put B_left(u,w)=f(u)g(u,w), B_right=B_e, then, with initial pair (u,v), length 2h has partition c^(2h)(B_right^h 1)_u(B_left^h 1)_v. Length 2h+1 has partition c^(2h+1)(A+1)(B_right^h 1)_u(B_left^h f)_v.

## Why the two twists are so close

The monic characteristic polynomials satisfy
```
P_0(X)−P_1(X)=(A²−1)(2A−X),       P_1(2A)=−A(A−1)².
```
For A≠1 the second identity implies λ_1>2A. Therefore λ_1>λ_0 for A<1, and λ_1<λ_0 for A>1 (compare the sign of P_0 at λ_1, noting the positive root and, for A<1, the negative other root). Near A=1, with δ=A−1,
```
λ_1−2A = δ²/2+O(δ³),   λ_1−λ_0=−δ³/2+O(δ⁴).
```
The certificate root A=1 occurs at t≈0.78788491, where both weighted radii are still above one. Their capacity roots are therefore in A<1, and the negative twist strictly wins. The explicit two-state computation reproduces the exponents 0.4417418226 and 0.4417879600. The tiny gap is a cubic effect rather than an unrelated numerical coincidence. No stronger arithmetic realization exponent is claimed here.

## Full Rényi pressure of the hidden word process

In the Frobenius model, a resolved history records the short bits and the two cubic classes at each position. The observed word has at most four resolved histories, one for each initial bit pair. For each r>0, grouping these histories before or after taking the r-th power changes the partition sum by at most a factor 4^|r−1|, by convexity or concavity; for r=0 count supports. Consequently the observed and resolved models have the same limiting pressure
```
P_e(r) = lim_(L→∞) (1/L) log Σ_words Pr(word)^r
       = −r log 2 + log λ_e((1/3)^r+(2/3)^r).
```
This is an observable pressure statement, not an interchange of raw finite-word derivatives and limits. Put h=−(1/3)log(1/3)−(2/3)log(2/3). The expansion at r=1 yields common Shannon entropy rate log 2+h, and common second pressure derivative
```
(1/3)log²(1/3)+(2/3)log²(2/3)−h²/2.
```
The first twist difference is cubic:
```
P_1(r)−P_0(r) = (h³/4)(r−1)³+O((r−1)^4).
```
Here log λ has first and second derivatives 1 and −1/2 at A=1, and its twist difference is −δ³/4. Thus the two sign twists agree through the Gaussian pressure term and are distinguished at the next order. It is a model law and finite-field certificate calculation, not an integer Pollock representation theorem.

## Replay

Check the parity-factorized finite partitions and recover the numeric certificate roots:
```js
console.log((()=>{
const lam=(e,A)=>{const h=e?1+A:A*A+A,k=(e?-1:1)*A*(A*A-1);return (h+Math.sqrt(h*h-4*k))/2};
function bis(f){let a=0,b=2;for(let i=0;i<60;i++){let t=(a+b)/2;if(f(t)>0)a=t;else b=t;}return (a+b)/2}
const A=t=>2**(-t)+3**(-t), cross=bis(t=>A(t)-1);
const tau=[0,1].map(e=>bis(t=>2**(-t)*lam(e,A(t))-1));
let checks=0;
for(let e=0;e<2;e++)for(const A of [.2,.5,.9,1,1.05,1.3,2,3])for(let L=1;L<=20;L++){
 const f=[e?1:A,e?A:1],g=(u,w)=>(e^u^w)?1:A;
 const BR=f.map((_,u)=>f.map((fy,w)=>g(u,w)*fy)),BL=f.map((fu,u)=>f.map((_,w)=>fu*g(u,w)));
 const times=(B,x)=>B.map(r=>r.reduce((s,a,i)=>s+a*x[i],0));
 let d=[1,1,1,1],u=[1,1],v=L%2?f:[1,1];
 for(let k=0;k<L;k++)d=d.map((_,i)=>f[i%2]*(g(i>>1,0)*d[2*(i%2)]+g(i>>1,1)*d[2*(i%2)+1]));
 for(let k=0;k<(L>>1);k++){u=times(BR,u);v=times(BL,v)}
 for(let i=0;i<4;i++){const w=u[i>>1]*v[i%2]*(L%2?1+A:1);if(Math.abs(d[i]-w)>1e-11*Math.max(1,w))throw Error('partition');checks++}
}
return {cross,tau,exponents:tau.map(v=>v/2),checks};
})());
```
