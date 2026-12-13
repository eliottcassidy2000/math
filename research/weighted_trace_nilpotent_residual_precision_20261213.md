# Residual nilpotence boosts precision of weighted trace powers

**Status: PROVED.** Let O be a mixed-characteristic DVR, v(π)=1 and e=v(p). Let B=A+H with H in π^k M_n(O), k≥1, and suppose A^l belongs to π M_n(O) for some l≥1. For t≥1 put a=v_p(t) and L=ceil(t/l). Then
```
v(tr(B^t)−tr(A^t)) ≥ min_(0≤s≤a) [ k p^s + max(0,L−p^s) + e(a−s) ].
```
This adds a residual-nilpotence bonus to the [unrestricted input-depth guarantee](https://github.com/eliottcassidy2000/abstract-structures/blob/5bcad13ab6558f3006a1cd9ea616872f1b3d7783/matrix-tournament/ramified-weighted-trace-precision-and-frobenius.md). For example, with p=2, e=1, t=64, k=3 and residual nilpotence index four, the trace difference has valuation at least **24**, versus **9** without residual information. A single changed edge on a weighted four-cycle attains 24.

## Mark a perturbation before rotating

For j≥1 let T_j sum trace words in the expansion of (A+H)^t with exactly j perturbation letters H. Mark one of those j positions. Weighted cyclic invariance gives
```
j T_j = t ⋅ sum of the same words with H in the first position.
```
It is a literal identity with multiplicities, including words of shorter orbit period; we only divide in the fraction field. Such a word has j gaps of lengths u_i≥0 in its A-runs with sum t−j. Because A^l is π-divisible, its trace has valuation at least
```
k j + Σ floor(u_i/l) ≥ k j + max(0,L−j).
```
The last inequality uses u_i mod l≤l−1 and integral rounding. Directly summing words gives that baseline for T_j; the marked identity adds e max(0,a−v_p(j)). The function j↦kj+max(0,L−j) is nondecreasing. For v_p(j)=s≤a use j≥p^s; for v_p(j)>a use the lower bound at p^a with no extra orbit factor. Taking the minimum proves the result.

This uses the *residual nilpotence index*, not nilpotence of the original integral matrix. The common residual classes of A and B have the same index. Neither a determinant inverse nor an unmarked permutation is needed.

## Exact witnesses in unramified rings

For e=1 and k≥2 the minimum is the s=0 term, k+L−1+a: each increase from 1 to p^s in the monotone term costs at least (k−1)(p^s−1)≥s. Let l=p^b with b≤a. Take a directed l-cycle whose weights are 1 except its closing weight p; change that edge to p+p^k. Then the residual graph is a directed path, of nilpotence index l, and the trace difference is
```
l p^L ((1+p^(k−1))^L−1).
```
For odd p, or for p=2 and k≥3, the scalar parenthesis has valuation k−1+v_p(L), exactly: at each p-power step the linear binomial term is uniquely lowest, and prime-to-p powers preserve the valuation. This proves sharpness in those ranges, including the four-cycle example. We make no sharpness claim for all indices and all ramification.

Another sharp family is e=k=1 and t=p^a with l=p^b. The minimizer is s=a−b, giving b+p^(a−b). Change the closing edge from 0 to p; the trace difference is exactly l p^(p^(a−b)).

## Finite checks

The exact check below covers 384 matrix perturbations and 108 scalar cycle witnesses. The general lower bound, including the ramified case, is analytical.
```js
let checks=0;
const val=(a,p)=>{if(a===0n)return Infinity;let i=0;while(a%p===0n){a/=p;i++;}return i;};
const draw=(()=>{let x=20261213;return n=>{x=(Math.imul(x,1664525)+1013904223)>>>0;return x%n;};})();
const mul=(A,B)=>A.map((r,i)=>r.map((_,j)=>r.reduce((z,a,k)=>z+a*B[k][j],0n)));
function tr(A,t){let B=A.map((r,i)=>r.map((_,j)=>BigInt(i===j)));while(t){if(t%2)B=mul(B,A);t>>=1;if(t)A=mul(A,A);}return B.reduce((z,r,i)=>z+r[i],0n);}
function vp(t,p){let a=0;while(t%p===0){a++;t/=p;}return a;}
function bound(t,p,k,l){const a=vp(t,p),L=Math.ceil(t/l);return Math.min(...Array.from({length:a+1},(_,j)=>k*p**j+Math.max(0,L-p**j)+a-j));}
for(const p of [2,3,5])for(let n=1;n<=4;n++)for(let k=1;k<=4;k++)for(const t of [3,4,6,8,9,12,16,25]){
 const P=BigInt(p),A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(draw(11))*(j>i?1n:P))),B=A.map(row=>row.map(v=>v+P**BigInt(k)*BigInt(draw(9))));
 if(val(tr(B,t)-tr(A,t),P)<bound(t,p,k,n))throw Error([p,n,k,t]);checks++;
}
for(const p of [2,3,5])for(let b=0;b<=2;b++)for(let a=b;a<=4;a++)for(const k of [1,3,4]){
 const l=p**b,L=p**(a-b),P=BigInt(p);
 const x=k===1?0n:P,y=x+P**BigInt(k);
 const v=val(BigInt(l)*(y**BigInt(L)-x**BigInt(L)),P);
 if(v!==bound(p**a,p,k,l))throw Error([p,a,b,k,v]);checks++;
}
if(checks!==492)throw Error(checks);
```
