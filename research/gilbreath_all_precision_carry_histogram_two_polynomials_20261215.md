# Two short polynomials count the all-precision shared carry bank

This aggregates the [all-borrow marked-site decoder](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md) without visiting the addresses. For dyadic depth N=2^k and width B=2^b with 0≤b≤k, put m=k−b. For h≥t≥0 write
```
W(h,t)=pop(t)+pop(h−t)−pop(h).
```
Define P_m(z)=sum_(0≤t≤h<2^m) z^W(h,t), and Q_m(z)=sum_(0≤t≤h<2^m) z^min(W(h,t),W(h,t−1)), with W(h,−1)=infinity. Then the **whole surcharge histogram** is
```
H_(k,b)(z) = B(B+1)/2 P_m(z)
           + B(B−1)/2 [Q_m(z)+2^m].
P_m(z) = [[3,z],[1,3z]]^m [0,0 entry].
Q_0=1; Q_m=Q_(m−1)+3P_(m−1)−2^(m−1).
```
In the P formula take the upper-left entry of the matrix power. Each coefficient of z^j counts all named sites requiring j extra bits of modulus before they enter the bank. In particular at modulus 2^s the number of bits read is Σ_j max(0,s−1−j)[z^j]H. For B≥N every interval is saturated already and H is the constant NB+N(N−1)/2. The recurrence takes O((k−b)^2) coefficient operations and O(k−b) storage, irrespective of the number of carrier sites.

## Why a borrow entering the high block never helps on these widths

Write u=Bh+a and physical site x=Bt+r, with 0≤a,r<B. Its offset window through block t always contains the low zero if t≤h. This produces W(h,t). The tail of block t−1, if t≥1, consists of low offsets >r. When r<a it contains a and realizes W(h,t−1). The only other possibility is an incoming borrow into the high block. On the interior t≤h, this branch cannot win, irrespective of its low cost: its high cost alone is
```
W_1(h,t−1) = pop(t−1)+pop(h−t)−pop(h)+1
            = W(h,t)+v₂(t) ≥ W(h,t).
```
Any incoming borrow in the prefix likewise cannot beat the zero choice: for fixed high offset it only adds possible borrow columns, never removes them. So for t≤h the surcharge is exactly W(h,t) when r≥a, else the smaller adjacent cost. There are B(B+1)/2 pairs (a,r) with r≥a and B(B−1)/2 with r<a. The one possible tail block t=h+1 contributes r<a and always sees offset u itself, so its surcharge is zero. This gives H.

For P, a binary column with incoming borrow 0 has 3 pairs leaving 0 and 1 leaving 1, and with incoming borrow 1 has 1 leaving 0 and 3 leaving 1. Weight an outgoing borrow by z. Close the m columns with no final borrow. For Q, if h=2g+1, the two offsets 2v and 2v+1 have identical costs W(g,v); the even offsets compare to the previous high offset while the odd offsets compare to their identical mate. This contributes Q_(m−1)+P_(m−1). If h=2g, an even offset beats both of its odd neighbors whenever present: subtracting the latter changes the cost by the difference of v₂(t) and v₂(h−t+1), from the popcount formula. Hence each high offset v supplies the min for its even and following odd position, except the last which supplies once. This contributes 2P_(m−1)−2^(m−1). The result adds both classes.

At k=5 and widths 1,2,4,8,16,32 the recurrence gives exactly the known histograms, including (516,78,30) for width 4. Checked all 180,764 sites through k=7 and power-of-two widths through 2N against explicit window minimization. This is about formal read budgets, not actual prime sign distributions or the unit wall. The [irregular-address isoperimetry](https://github.com/eliottcassidy2000/math/blob/004e3c555efac6b5ac9b32ccbe144f302b78a09d/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md) is a separate extremal problem.

## Replay
```js
function pop(n){let a=0;for(;n;n&=n-1)a++;return a;}
function wt(u,v){return pop(v)+pop(u-v)-pop(u);}
const add=(...xs)=>Array.from({length:Math.max(...xs.map(x=>x.length))},(_,i)=>xs.reduce((a,x)=>a+(x[i]??0),0));
const scl=(c,x)=>x.map(y=>c*y);
function polys(m){let P=[1],J=[0],Q=[1];for(let j=0;j<m;j++){const P0=P;[P,J]=[add(scl(3,P),J),[0,...add(P,scl(3,J))]];Q=add(Q,scl(3,P0),[-(2**j)]);}return [P,Q]}
function histogram(k,b){if(b>k){return [(2**k)*(2**b)+(2**k)*(2**k-1)/2];}
 const [P,Q]=polys(k-b),B=2**b,phi=B*(B-1)/2;
 return add(scl(B*(B+1)/2,P),scl(phi,Q),[phi*2**(k-b)]);
}
let n=0;
for(let k=0;k<=7;k++)for(let b=0;b<=k+1;b++){
 const B=2**b,N=2**k,out=Array(k+1).fill(0),f=histogram(k,b);
 for(let u=0;u<N;u++)for(let x=0;x<u+B;x++){let h=99;for(let v=Math.max(0,x-B+1);v<=Math.min(x,u);v++)h=Math.min(h,wt(u,v));out[h]++;n++}
 if(out.some((x,j)=>x!==(f[j]??0)))throw Error([k,b,out,f]);
}
console.log({n,k5:[0,1,2,3,4,5].map(b=>histogram(5,b))});
```
