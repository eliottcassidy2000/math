# Frobenius-equivariant two-bank palettes: exact sizes in twice-odd degree

This extends [Shannon's equivariant banks and subfield trace criterion](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md), and distinguishes it from [one-erasure robustness without equivariance](https://github.com/eliottcassidy2000/math/blob/d900faa7985ed788f442234a3a1856f9f466788d/research/two_bank_frobenius_palettes_one_erasure_walsh_bounds_20261214.md).

**Theorem.** In degree e=2m with m odd, the smallest Frobenius-stable nonzero palette for two equivariant banks with the swap has **2^(m+1)−1** labels. In any even degree, with the full nonzero palette, a single erased label can be tolerated while retaining swap-equivariance if and only if it is outside F₄^×. These are marked compiler laws, not ordinary Hamilton-path count selectors or an absolute shtuka.

## Exact minimum for e=2m

Let K=F_(2^m), F=F_(2^(2m)), and choose α in F₄ with α²+α+1=0. The key lower bound is not naive pair-counting. At every digit a in K the two marks must be interchanged by x↦x^(2^m), because m is odd. They are therefore a nonzero-mark pair (x,x^(2^m)) with relative trace a. Each nonzero trace requires a pair of distinct marks, different trace fibers are disjoint, and for trace zero at least one mark is needed. This gives 2(|K|−1)+1.

For equality take
```
 S = {1} ∪ α K^× ∪ α² K^× .
```
The lines are distinct because α∉K, and Frobenius permutes them since α² and α⁴=α are interchanged. For any divisor j of 2m, the odd part k of j divides m, and k is odd.

- At odd j=k the quadratic subfield F_(2^(2k)) contains the two marks αa,α²a for every nonzero a∈F_(2^k), and the relative trace is a. For zero use 1.
- At even j=2k the two F_(2^k)-lines are complementary in F_(2^(2k)). Every element off those lines is a sum of one nonzero element from each. A nonzero element on either line is a sum of two nonzero elements on that line for k≥2; zero is a repeated mark. For k=1 the palette restriction is the whole of F₄^×, which also gives all sums.

Together these are exactly the fixed-subfield tests. For each full Frobenius orbit of digits, choose one tuple at a representative fixed by the appropriate iterate of the swapped action, then transport it; the fixed tests ensure consistency. This gives degrees 2,6,10,14,18 palette sizes 3,15,63,255,1023. Degree 8 is not covered by the formula.

## Exact erasure firewall in every even degree

An equivariant decoder cannot use any member of a Frobenius orbit containing an erased label: equivariance would force that label in another decoded digit (allowing swapping does not alter the palette). Conversely it suffices to check the standard subfield criterion after deleting the entire orbit. In particular the decoder for digit zero has to be (1,1): its two marks coincide and its repeated mark is Frobenius-fixed. The decoder for digit one must use the pair α,α², the two roots of x²+x+1. Thus **all three nonzero F₄ labels are compulsory; no palette can guarantee arbitrary one-label erasure in the equivariant model**, unlike the unmarked robustness model.

For completeness any other single label can be erased from the full palette. In an even subfield of degree j≥4, its erased orbit either misses the subfield or removes at most j labels. The remaining size is ≥2^j−1−j>2^(j−1), so every additive translate intersects it and every required sum survives. The degree-two subfield is unchanged. For odd j≥3 the trace from the quadratic subfield has 2^j preimages of any nonzero target; the erased orbit removes at most 2j there, so every nonzero trace survives. For zero the protected label 1 suffices. The odd j=1 test is unchanged. This also explains the distinction between allowing a freshly chosen marked decoder after erasure and demanding Frobenius transport from an unchanged incomplete orbit.

## Replay of every subfield test in five degrees

```js
for(const [m,poly] of [[1,3],[3,11],[5,37],[7,131],[9,529]]){
 const q=1<<m, n=q*q, e=2*m;
 const mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return s;};
 for(let a=1;a<q;a++){let y=1,x=a,k=q-1;while(k){if(k&1)y=mul(y,x);x=mul(x,x);k>>=1;}if(y!==1)throw Error("not a field");}
 const F=x=>{const a=x&(q-1),b=x>>m,z=mul(b,b);return (mul(a,a)^z)|(z<<m);};
 const pow=(x,d)=>{while(d--)x=F(x);return x;};
 const S=[1];for(let t=1;t<q;t++)S.push(t<<m,(t<<m)|t);
 const U=new Set(S);
 if(U.size!==2*q-1||!S.every(x=>U.has(F(x))))throw Error("stability");
 for(let k=1;k<=e;k++)if(e%k===0){
   const hit=new Uint8Array(n);
   if(k&1){for(const x of S)if(pow(x,2*k)===x)hit[x^pow(x,k)]=1;}
   else{const T=S.filter(x=>pow(x,k)===x);for(const x of T)for(const y of T)hit[x^y]=1;}
   for(let x=0;x<n;x++)if(pow(x,k)===x&&!hit[x])throw Error([m,k,x]);
 }
 console.log(e,S.length);
}
```
