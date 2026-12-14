# Odd-strip prime-label words minimizing both minority weight and switches

Start from [Lagrange's exact Newton word for an all-odd strip](https://github.com/eliottcassidy2000/math/blob/8bd74a8f52c4f63eeeaf41761a2732dc5d445add/research/gilbreath_odd_run_pascal_residue_rigidity_20261214.md). Normalize adjacent odd-prime gaps by two. A depth-\(r-1\) all-odd run forces its mod-4 prime labels to lie in the dyadic periodic binary Newton family \(\Delta^r b=1\), with exact period \(P=2^{1+\lfloor\log_2r\rfloor}\). This note solves the joint equality case of the weight and cyclic-switch lower bounds inside that family.

Let the specified label be 1, let \(w=P/2^{\operatorname{popcount}(r)}\) be its minimum weight, and let \(Q=2^{v_2(r)}\). The minimum cyclic switch count is \(2w/Q\), since \(\operatorname{popcount}(r-1)=\operatorname{popcount}(r)-1+v_2(r)\). Write \(E(s)=\sum_{j:s_j=1}2^{\#\{i<j:s_i=0\}}\), using the address bits of \(s\). The number of words simultaneously minimizing weight and switches, at a specified origin and specified label, is
\[
 \boxed{Q\,2^{E(r/Q)}}.
\]
They are precisely the \(Q\)-fold constant stretches of minimum-weight words in the odd-order family \(\Delta^{r/Q}c=1\), together with the \(Q\) possible alignment phases.

## Proof

At weight \(w\), the graph classification in the source fixes each occupied bit of \(r\) as a function of lower unoccupied bits on the 1 positions. For the lowest occupied bit, at index \(\log_2Q\), these lower free bits are exactly the low \(\log_2 Q\) bits. Thus on all 1 positions the \(Q\)-bit is a function of the address modulo \(Q\), independent of higher bits. Consequently two positions separated by \(Q\) cannot both be 1: their low bits agree and the \(Q\)-bit differs. The statement holds cyclically as \(P\) is a multiple of \(2Q\).

Every cyclic 1-run therefore has length at most \(Q\), and attaining \(2w/Q\) switches requires that every 1-run have length exactly \(Q\). A block of \(Q\) consecutive 1s determines the function of the low bits specifying the \(Q\)-bit. If it begins at \(u\bmod Q\) with \(u\ne0\), that function has its only internal step at \(u\); if \(u=0\), it is constant. All 1-runs must therefore have the same alignment modulo \(Q\). After shifting by that alignment each aligned \(Q\)-block has a constant bit. Conversely such a stretched word from the odd-order family has minimum weight, and since minimum-weight odd-order words have the low occupied bit fixed, their 1s are isolated; the stretch achieves the switch bound.

To see the correspondence of equations, the stretch \(c_{\lfloor i/Q\rfloor}\) exactly turns \(\Delta^r=(1+S^Q)^{r/Q}\) into the order-\(r/Q\) difference on block labels. A cyclic shift commutes with the difference. The alignment phase is unique, because the word is nonconstant and its switch addresses fix their class mod \(Q\). Apply the original weight-only counting formula to the quotient, obtaining \(Q\,2^{E(r/Q)}\).

For comparison, the switch-only extremizers number \(2^{1+E(r-1)}\) when \(r\ge2\): \(\Delta b\) ranges over the order-\(r-1\) family, with exactly two antecedents in the order-\(r\) family by Newton integration. At \(r=1\) there are two alternating words. Within the weight-minimum family, an excess of \(s\) 1-runs over the minimum is equivalent to total missing length \(Qs\) when each run is compared to a block of length \(Q\). This prices defects from the joint pattern but does not assert that primes attain the weight minimum.

| Half-gap depth | Newton order | Minimum-weight patterns | Minimum weight AND switches |
|---|---:|---:|---:|
| 23 | 24 | 65,536 | 32 |
| 25 | 26 | 1,024 | **64** |
| 26 | 27 | **64** | **64** |

The two appearances of 64 have different reasons: at order 26 they are the two alignments of 32 compressed words. At order 27 every minimum-weight word already has isolated 1s.

## Archive routes and scope

[Curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) separate the modulus address from the response. [Clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) warns that equal periods do not identify internal behavior. [Quadratic Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) distinguish minimum weight from a second test on the arrangement of addresses. The binary classification is conditional on observing an odd strip. It does not show that any prescribed pattern occurs repeatedly in the true prime residue tape, or bound the integer heights of the odd cells.

The replay exhausts all Newton words through order 16, then all minimum-weight words for the three orders in the table.

```js
function P(r){let y=1;while(y<=r)y*=2;return y;}
function pc(x){let k=0;while(x){x&=x-1;k++;}return k;}
function E(r){let d=0;for(let j=0;(1<<j)<=r;j++)if(r>>j&1)d+=2**(j-pc(r&((1<<j)-1)));return d;}
function lowpow(r){return r&-r;}
function sw(word,n){const mask=n===32?0xffffffff:(1<<n)-1;return pc((word^((word>>>1)|((word&1)<<(n-1))))&mask);}
function mk(n,j){let z=0;for(let i=0;i<n;i++)if((i&j)===j)z|=1<<i;return z;}
for(let r=1;r<=16;r++){
 let n=P(r),w=n/2**pc(r),z=n/2**pc(r-1),q=lowpow(r),c=0,swc=0;
 let row=mk(n,r),taps=Array.from({length:r},(_,j)=>mk(n,j));
 for(let i=0;i<1<<r;i++){
  if(i)row^=taps[31-Math.clz32(i&-i)];
  const s=sw(row,n);if(s===z)swc++;if(pc(row)===w&&s===z)c++;
 }
 if(c!==q*2**E(r/q)||swc!==(r===1?2:2**(1+E(r-1))))throw Error(r);
}
function census(r){
 const n=P(r),q=lowpow(r),a=[],free=[],ones=[];
 for(let j=0;(1<<j)<n;j++)((r>>j)&1?ones:free).push(j);
 for(const j of ones)a.push(free.filter(i=>i<j));
 let w=0,s=0;
 for(let m=0;m<2**E(r);m++){
   let bits=0;
   for(let i=0;i<n;i++){
    let k=0,ok=true;
    for(let j=0;j<a.length;j++){let h=0;for(const x of a[j])h=2*h+((i>>x)&1);if(((m>>(k+h))&1)!==((i>>ones[j])&1))ok=false;k+=2**a[j].length;}
    if(ok)bits|=1<<i;
   }
   w++;s+=+(sw(bits,n)===n/2**pc(r-1));
 }
 if(s!==q*2**E(r/q))throw Error(r);
 return [r,w,s];
}
console.log([24,26,27].map(census));
```
