# How many corrected-row tapes use the first prime period extension?

The [sharp universal period](https://github.com/eliottcassidy2000/math/blob/b27720d86a6610d10947bc375c47f756430f0b0d/research/gilbreath-corrected-row-sharp-period-any-prime-and-phase.md) tells us the longest clock needed to cover every input consistent with the corrected row. A different question is how many inputs already fit the first extension Q to pQ. This count is exact:
```
R = Z/p^k,   u = p^v_p(Q),   l = u(p−1),   d≥1.
number of labelled tapes with input period dividing pQ
and corrected depth-d row period dividing Q = p^[kQ + min(d,k l)].
```
The period convention includes all proper divisors, and we do not identify different cyclic starting positions. Exactly p^[kQ + min(d,k l)]−p^{kQ} of these tapes need a p-part of period strictly greater than that of Q. Indeed among divisors of pQ the complementary class is exactly period dividing Q; all p^{kQ} tapes of that period automatically pass. The fraction of all pQ-periodic input tapes passing is p^[min(d,k l)−k Q(p−1)]. The count saturates at depth k l; the fraction then reaches one only if Q is a power of p. With a nontrivial prime-to-p part of Q, the noncentral phases never acquire extra modes (see the [multiple-extension saturation theorem](https://github.com/eliottcassidy2000/math/blob/2b31eb750e3e38ccfe00f696fee71603cc148d38/research/gilbreath-corrected-phase-multiple-prime-extensions-sharp-saturation.md)). This is a census, not a typical-period claim for prime gaps.

## Cyclotomic count

Put t=S−1, g=(1+t)^Q−1, and h=((1+t)^(pQ)−1)/g. The simultaneous Fourier-free recurrence quotient is
```
R[t] / (g t^d, g h).
```
To see the count directly, each R-linear functional on this quotient gives a tape via a_i=λ(S^i). Conversely the tape fixes the moments on polynomial powers and factors through both relations. Since S^pQ=1 the quotient describes a cyclic tape in either time direction. Its finite additive group and its R-linear dual have the same order, as seen on cyclic factors Z/p^j for j≤k. Reduction modulo g gives a quotient of size p^{kQ}; its kernel is isomorphic to R[t]/(t^d,h) by multiplying by the monic g.

Now work in Z_p[[t]]. We have h(0)=p and h mod p has t-adic order l, since it is g^(p−1) mod p and g has order u mod p. Thus h=p U+t^l V for units U,V in Z_p[[t]]: put the lower coefficients into pU and the coefficients starting at degree l into t^l V. The constant of U is 1, and of V is a unit. In A=Z_p[[t]]/(h) this implies (p^k)=(t^(k l)). Also t is not a zero divisor in A: if t a=h b in the series ring, compare constants to get p b(0)=0, hence b=t b_1, and cancel t. Finally A/(t)=F_p. Each successive layer (t^i)/(t^(i+1)) is therefore an additive copy of F_p. Truncating by t^d and p^k leaves exactly p^min(d,k l) elements. The formal series quotient gives the same finite answer as the polynomial presentation because t^d is already imposed.

## Finite checks and limits

At (p,k,Q)=(2,3,2) the counts at depths 1,…,7 are 128,256,512,1024,2048,4096,4096. The baseline Q-periodic count is 64; saturation occurs at depth 6. At (3,1,3) the corresponding counts are 81,243,729,2187,6561,19683,19683. The replay tests all labelled pQ-periodic residue tapes in ten small parameter families. No band-to-gap reconstruction or prime admissibility is used. In particular the count does not locate real prime tapes or close the Gilbreath wall.

```js
function check(p,k,Q){
 let u=1;while(Q%(u*p)===0)u*=p;
 const r=p**k,N=p*Q, out=new Array(7).fill(0);
 for(let x=0;x<r**N;x++){
   const a=Array.from({length:N},(_,j)=>Math.floor(x/r**j)%r);
   let b=a.map((v,j)=>(a[(j+Q)%N]-v+r)%r);
   for(let d=1;d<=out.length;d++){
     b=b.map((v,j)=>(b[(j+1)%N]-v+r)%r);
     if(b.every(v=>v===0))out[d-1]++;
   }
 }
 if(out.some((v,j)=>v!==p**(k*Q+Math.min(j+1,k*u*(p-1)))))throw Error([p,k,Q,out]);
 return out;
}
const cases=[[2,1,1],[2,2,1],[2,4,1],[2,3,2],[2,2,3],[2,1,4],[3,2,1],[3,1,2],[3,1,3],[5,1,1]];
console.log(cases.map(a=>[a,check(...a)]));
```
