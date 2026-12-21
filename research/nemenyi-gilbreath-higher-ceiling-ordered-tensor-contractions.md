# Higher overflow bits from the ordered Gilbreath omission tensor

The [ordered top-layer theorem](https://github.com/eliottcassidy2000/math/blob/e7737c93e159e6f97783211fec91c41a64fe390c/research/heraclitus-gilbreath-top-omission-prefix-suffix-modfour-pairing.md) gives a parity checksum for the first escape from a binary ceiling. Here the ceiling is an arbitrary integer: on all proper omission masks the height is in `{0,...,r-1}`, and on the full mask the height is H. This is a different test for each ceiling, not an assumption that binary pure failure tables exist at all the widths below.

## At the degree threshold, contract the top tensor

Let k=rd with r≥3, d≥1, and let h be the integer height table of an ordered absolute-difference tape at a fixed terminal site. Assume its multilinear degree is at most d. Write its top coefficient parity on d-sets as
```
f(U)=c + sum_i p_i [1,...,i ⊆ U] + sum_j q_j [k-j+1,...,k ⊆ U].
```
All top coordinates and ensuing contractions are over F2. The prefix–suffix basis above applies since d≤k−2. Define C_r(f) as the sum of products of f over all unordered partitions of the k marked sites into r d-sets. Then
```
binom(H,r) mod 2 = C_r(f).
```
Indeed, reduce the falling factorial of h in the integer Boolean ring (x_i²=x_i). It is zero on every proper mask, so the coefficient of the full monomial is H(H−1)...(H−r+1). Only the highest power h^r can contribute. At degree rd its factors must be exactly d-sets, disjoint and covering the sites. Each unordered partition contributes r! identical products. Cancel r! over the integers *before* taking parity.

## Exact contraction

On expanding C_r, any two nonconstant prefix labels would occupy the same left endpoint in distinct blocks, which is impossible. The same holds at the right endpoint. Thus at most two blocks can use nonconstant labels, and every contraction at r≥3 is divisible by c as a Boolean polynomial.

Let M(s,d) count unordered partitions of sd labeled points into s unlabeled d-sets, including M(0,d)=1, and write s₂ for binary digit sum. For s≥1, factorial valuations give
```
v₂(M(s,d)) = s(s₂(d)-1) + s₂(s) - s₂(sd).
```
Since s₂(sd)≤s₂(s)s₂(d), M(s,d) is even whenever s≥2 and d is not a power of two. If d is a power of two, M(s,d) is odd for every s. A term selecting j boundary blocks contains M(r−j,d) as a factor. Consequently:

* If d is not dyadic and r≥4, the entire contraction is zero.
* If d is not dyadic and r=3, only prefix–suffix terms survive. For x=d−i and y=d−j, their coefficient is the parity of the multinomial with sizes x,y,d. It is one iff x,y,d have pairwise disjoint binary supports. Thus C₃=c times that restricted bilinear pairing.
* If d is dyadic, a single boundary block has odd multiplicity, and the two boundary blocks have odd multiplicity exactly when x AND y=0. The remaining (r−2)d points have all low bits zero, so they cause no carry in the multinomial parity test. Hence
```
C_r = c [1 + sum_i p_i + sum_j q_j + sum_{(d-i)&(d-j)=0} p_i q_j].
```

For dyadic d the bracket is exactly the r=2 pairing at c=1. For nondyadic d and r=3, the surviving x are precisely the submasks of the complement of d below its top bit. On these indices the disjointness matrix factors as the Boolean-submask incidence matrix times its transpose, so its rank is t=2^(floor(log₂ d)+1−s₂(d)). The one-class counts among all 2^(2d+1) top vectors are 2^(2d−1)−2^(2d−t−1) in this case, and 2^(2d−1)−2^(d−1) for dyadic d at any r≥3. For the latter, completing the square gives an invertible d-by-d bilinear pairing on the c=1 section, with no constant term, as in the r=2 proof. These counts are of top vectors, not full integer tables.

## A family of stronger Gilbreath tests

For r=2^a≥4 the checksum reads bit a of H by Lucas. In particular at r=4, if d is not a power of two, a tape of degree ≤d on 4d marked sites cannot stay ≤3 on every proper mask and end at H in 4,5,6,7 modulo 8. So a twelve-site first crossing to H=4,5,6 or 7 needs degree at least four, not merely the degree-three bound from h(h−1)(h−2)(h−3). This is an exclusion of low-degree omission tables, not a bound on H for arbitrary tapes, or a proof about consecutive primes. The all-binary threshold with r=2 is the separate original mod-four case.

The check below directly counts partition parity by choosing the block containing the least unused site and compares it against the compressed formula. The 920 checks exhaust the listed top vectors.

```js
function checks(d,r,trials){
 const n=d*r, full=(1<<n)-1, lists=Array.from({length:n},()=>[]);
 for(let x=1;x<=full;x++){let z=x,c=0;while(z){z&=z-1;c++}if(c===d)lists[31-Math.clz32(x&-x)].push(x);}
 let checked=0;
 for(let t=0;t<trials;t++){
  const word=t< (1<<(2*d+1))?t:((t*2654435761)>>>0), c=word&1, p=(word>>1)&((1<<d)-1), q=(word>>(1+d))&((1<<d)-1);
  const f=x=>{let b=c;for(let i=1;i<=d;i++){const m=(1<<i)-1;if((x&m)===m)b^=(p>>(i-1))&1;if(((x>>(n-i))&m)===m)b^=(q>>(i-1))&1}return b};
  function solve(rem){if(!rem)return 1;let b=0;for(const x of lists[31-Math.clz32(rem&-rem)])if((rem&x)===x&&f(x))b^=solve(rem^x);return b}
  const odd=(d&(d-1))===0;let pred=odd?c:0;
  if(c&&(odd||r===3))for(let i=1;i<=d;i++)for(let j=1;j<=d;j++){
   const x=d-i,y=d-j;if((x&y)===0&&(odd||((x|y)&d)===0))pred^=((p>>(i-1))&(q>>(j-1))&1);
  }
  if(odd&&c){let x=p^q;while(x){pred^=1;x&=x-1}}
  if(solve(full)!==pred)throw Error([d,r,t,pred,solve(full)]);checked++;
 }
 return checked;
}
const cases=[[1,3,8],[1,4,8],[1,8,8],[2,3,32],[2,4,32],[2,5,32],[2,6,32],[3,3,128],[3,4,128],[4,3,512]];console.log(cases.map(([d,r,t])=>checks(d,r,t)).reduce((a,b)=>a+b,0));
```
