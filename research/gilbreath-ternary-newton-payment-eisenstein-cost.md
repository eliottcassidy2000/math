# The ternary flip cost is not the parity bound with 2 replaced by 3

The [odd-payment theorem](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md) evaluates a signed switch at −1. At a cube root of unity, the analogous bound has two alternating forms. For payments **not divisible by 3**, the flip count at grade 2k+1 is at least 2·3^k; at grade 2k≥2 it is at least 4·3^(k−1). The bounds are sharp through grade four: 2,4,6,12. At grade five the residue lower bound 18 is not enough: the exact answer is **20**, and at 20 flips the minimum span is **28**.

## The residue-valued obstruction

For a signed switch P(z)=(z−1)^r Q(z), let q be the vector of sums of the coefficients of Q in the three residue classes modulo 3. Denote cyclic rotation of coordinates by R, and put T=R−I. The corresponding residue vector of P is v=T^r q. Its l1 norm is bounded above by the number of flips. On the sum-zero lattice, T²=−3R because I+R+R² acts as zero. Modulo 3, on the full lattice, T²q is constant with value Q(1) (mod 3).

* For r=2k+1, v=(−3)^k R^k Tq, with Tq nonzero and of sum zero. Minimal l1 norm 2 forces its shape to be a permutation of (1,−1,0).
* For r=2k≥2, v=(−3)^(k−1)R^(k−1) T²q. All three entries of T²q are nonzero modulo 3 and their sum is zero. Its l1 norm is at least 4.

Direct witnesses: {1} versus {0} at grade 1; {1,2} versus {0,3} at grade 2; {1,4,10} versus {0,6,9} at grade 3; {1,2,5,10,13,14} versus {0,3,6,9,12,15} at grade 4. The respective payments are 1, −2, 20, −70. Each example has all lower binomial moments equal.

## Why 18 is impossible at grade five

An 18-flip solution has v=(9,−9,0) up to permutation and signs; there can be no opposite-sign cancellations within any class. By translating and if necessary swapping the two masks, place its two classes at 0 and 1, so the lists are 3a and 3b+1. If there is one extra pair of opposite signs x,y in a common residue t, set h=(x−y)/3; with no extra pair set h=0. Let B₁ be the sum of the nine b values. Equality of square sums divided by 3, then reduced mod 3, gives B₁≡th. Equality of cube sums divided by 9, then reduced mod 3, gives B₁+1≡t²h. Thus 1≡t(t−1)h, impossible without the extra pair. Taking 19 flips is impossible because grade zero fixes the total count. At 20 the equation forces t=2 and h≡2 mod 3. Every 20-flip solution has the pure 9+9 block and exactly one extra opposite-sign pair, since any other scaled residue vector has l1 norm ≥36.

The 20-site witness is
```
add    0,6,8,9,12,15,18,21,24,27
remove 1,4,7,10,13,16,19,20,22,28
```
The payment is −1540. The lists are reflections about 14, agree on the first four moments, and have the prescribed residues. The replay uses only the necessary residue structure and matches exact lower moments. It excludes span ≤27 at optimal cost and finds one pair at span 28 up to swapping signs.

```js
function min20(M){const res=[[],[],[]];for(let i=0;i<=M;i++)res[i%3].push(i);
 function sub(V,n){const q=[];function f(i,k,a){if(!k){q.push(a);return;}for(let j=i;j+k<=V.length;j++)f(j+1,k-1,[...a,V[j]]);}f(0,n,[]);return q;}
 const out=[],key=(a)=>[1,2,3,4].map(k=>a.reduce((s,x)=>s+x**k,0)).join();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){const k=3-i-j,m=new Map();
 for(const b of sub(res[j],9))for(const y of res[k]){const B=[...b,y],k=key(B);const list=m.get(k)??[];list.push(B);m.set(k,list);}
 for(const a of sub(res[i],9))for(const x of res[k]){const A=[...a,x];for(const B of m.get(key(A))??[])if(!B.includes(x))out.push({A,B,pay:(A.reduce((s,x)=>s+x**5,0)-B.reduce((s,x)=>s+x**5,0))/120});}}
 return out;
}
if(min20(27).length||min20(28).length!==2
  ||min20(28).some(x=>Math.abs(x.pay)!==1540))throw Error("ternary census");
console.log(min20(28));
```

The all-grade bounds above are not asserted sharp beyond grade five. This is an exact constraint on frozen distinct-site repairs and is separate from consecutive-prime realizability.
