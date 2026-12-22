# Reflected repunit power anomalies: a complete orbit classification including 5 and 7

Let b>=5 be odd, h>=1, B=b^h, V=v2(B−1), L=oddpart(B−1). In the [signed half-word criterion](https://github.com/eliottcassidy2000/math/commit/0e47ef318b3cec4d7aa8dd8a8ea070237692c249), a new equal-image difference for a power of B+1 is measured by a nonzero signed sum C=A0+A1 of two length-h words, coefficients in [-2,2], with L|C. The extra dyadic depth is V−v2(C) when positive. We classify the **entire allowed nonzero C bank**, not just the maximum depth, for every b>=5 and h.

Write x=C/(B−1); the condition L|C says that x is dyadic, denominator dividing 2^V. Then positive x are exactly:

|base|stride|positive normalized C values|
|---|---|---|
|5|all|k/2^V, 1<=k<=2^(V−1)|
|7|odd|none|
|7|even|1/8,3/16,1/4,5/16|
|b>=9, b−1=2^alpha|all|1/2^alpha, 1/2^(alpha−1)|
|b>=9, b+1=2^beta|even|1/2^beta, 1/2^(beta−1)|
|all other cases|all|none|

Negative values are reflections. This completes the two small bases left open by the [all-large-base theorem](https://github.com/eliottcassidy2000/math/commit/f39ffa48eada3ad368acfcd4424771fba0e403f0), with the sharper entire-bank claim. In particular base5 has maximal extra depth V=2+v2(h) (odd h gives V=2), growing without bound on dyadic strides. Base7 has exactly depth4 at every even stride, zero at every odd stride. For b>=9 the earlier maximal-depth theorem follows immediately.

## Proof: the dyadic orbit instead of repeated splitting

A word C=sum c_i b^i, |c_i|<=2, yields x=C/(B−1) with the corresponding periodic signed b-ary digits. For b>=7 let w=2/(b−1)<=1/3. Such an x exists exactly when every centered iterate b^j x mod1 belongs to [-w,w] (and denominator divides 2^V), because a signed word gives that arc condition. Conversely for a centered orbit in the arc the integer carries d_j=b x_j−x_(j+1) satisfy |d_j|<3, so d_j are in [-2,2]. The orbit has period dividing h, and telescoping reconstructs the signed h-word. The sign convention reverses the digit order relative to little-endian, which does not affect the classification. For b=5, balanced base-five digits [-2,2] represent each integer in [−(B−1)/2,(B−1)/2] uniquely by ordinary division, including endpoints, proving the first row.

For b>=7 put alpha=v2(b−1), beta=v2(b+1), s=alpha+beta. A reduced dyadic numerator k/2^v has odd k. If v>s, then powers of b² form the full subgroup 1+2^s Z modulo2^v by LTE. The orbit therefore includes an equally spaced grid of 2^(v−s) points.

For b>=9 the arc has width at most1/2. Such an antipodal pair cannot fit inside it, except at the endpoints ±1/4 when b=9; these endpoints have denominator four, contradicting v>s. Thus v<=s. For b7, s=4, any v>=6 has at least four equally spaced points and cannot fit an arc of width2/3. At v=5, the antipodal pair forces the odd residue modulo16 to be 7 or9 (both r and r+16 need to be in [-10,10] modulo32). Multiplication by7 takes these to 1 or15 mod16, making the same test fail. So v<=4 there too.

At b7 the remaining positive reduced values are explicit: v=1 none, v=2 gives1/4, v=3 gives1/8, and v=4 gives3/16 and5/16 because 7 interchanges the last two numerators mod16. By LTE V=1 for odd h, V>=4 for even h. This is exactly the stated row, with no recursion or assumption about the length.

At b>=9, one of alpha,beta is1, the other t>=2. At v=t+1=s the odd numerator sees an antipodal shift after multiplication by b if b≡1 mod4, or an antipodal shift after multiplication by -b otherwise. Since centered arc membership is invariant under negation, the same width argument excludes v=s (even b9 endpoints have the wrong denominator). Thus v<=t, where multiplication by b acts as identity or negation. Only the size condition |k|/2^v<=2/(b−1) remains.

If alpha=t, write b−1=a2^t, a odd. If a>=3 then the smallest fraction 1/2^t exceeds the bound, so no phase. For a=1 the sole positive reduced possibilities are1/2^t,1/2^(t−1), because at v=t only numerators1 or2 could fit, and 2 is not reduced. Both denominators divide2^V for every h. If beta=t write b+1=c2^t with c odd. If c>=3 then 2/(c2^t−2)<1/2^t (t>=2), so no phase. For c=1 (b>=9 now t>=4) the same two positive values survive, and no others, since 2^t·2/(2^t−2)<3. Their denominators divide2^V exactly for even h. This concludes all cases.

## Exact signed split counts

The depth of x is its reduced dyadic denominator exponent v. Each signed sum digit c has exactly 3−|c| representations as a sum of two signed bits in {-1,0,1}. Different split words are distinct signed 2h-word differences under b>=5. These count *signed difference tapes*, not ordered pairs of binary sequences (zero differences there would retain extra common bits).

For qualifying b>=9 the two positive phases have all coefficients of absolute value1 and2 respectively (all plus in the Fermat base; alternating signs in the Mersenne base). Including both signs, exactly 2^(h+1) new tapes occur at maximal depth t and two at depth t−1. For b7 even h, the four positive periodic blocks, low digit first, are
    1/8: (-1,1), 3/16: (2,1), 1/4: (-2,2), 5/16: (1,2).
Consequently the exact counts by depth are depth2:2, depth3:2^(h+1), depth4:4·2^(h/2). These exhaust every eligible new signed difference. For b5 the count of distinct positive normalized phases of exact depth v is1 when v=1, and2^(v−2) for 2<=v<=V. The actual signed split count for each phase follows by expanding its unique balanced five-word and the same product formula.

## Replay

```js
for(let b of [5n,7n,9n,11n,13n,15n,17n,31n,33n,63n,65n])for(let h=1;h<=64;h++){
 let B=b**BigInt(h),L=B-1n,V=0;while(L%2n===0n){L/=2n;V++}
 let got=new Set(),cnt={};
 for(let k=1n;k<=2n*(B-1n)/(b-1n)/L;k++){
  let x=k*L,ok=true,weight=1n;for(let i=0;i<h;i++){
   let r=x%b;if(r>b/2n)r-=b;if(r>2n||r< -2n){ok=false;break}
   weight*=3n-(r<0n?-r:r);x=(x-r)/b;
  }
  if(ok&&x===0n){got.add(String(k));let z=k,v=V;while(z%2n===0n){z/=2n;v--}cnt[v]=(cnt[v]||0n)+2n*weight;}
 }
 let want=new Set(),power2=x=>(x&(x-1n))===0n;
 if(b===5n)for(let k=1n;k<=1n<<BigInt(V-1);k++)want.add(String(k));
 else if(b===7n&&h%2===0)for(let [a,d] of [[1n,8n],[3n,16n],[1n,4n],[5n,16n]])want.add(String(a*(1n<<BigInt(V))/d));
 else if(b>=9n&&(power2(b-1n)||(h%2===0&&power2(b+1n)))){
  let t=power2(b-1n)?b-1n:b+1n;want.add(String((1n<<BigInt(V))/t));want.add(String(2n*(1n<<BigInt(V))/t));
 }
 if(got.size!==want.size||[...got].some(k=>!want.has(k)))throw Error(String(b)+":"+h);
 if(b===7n&&h%2===0&&(cnt[2]!==2n||cnt[3]!==2n**BigInt(h+1)||cnt[4]!==4n*2n**BigInt(h/2)))throw Error("split");
}
```

Archive routes: [dyadic Tate splitting marked ratio-orbit residues](https://github.com/eliottcassidy2000/math/commit/38e0e68429a5087a7c2acaf9d965f8fc5d170c05), [Petersen Frobenius exact finite depth at 2](https://github.com/eliottcassidy2000/math/commit/321b27ae01db8546b70d2511d4cc1dd5b6352612), [balanced quinary nine-coordinate cover](https://github.com/eliottcassidy2000/math/commit/b5292bfd1ee5927ae7386fc89a91b5dfbb2f6c77). The marked orbit captures the exact visibile dyadic depth, not just a factor of the radix. This does not assert a Fermat-prime cutoff or a pi-specific approximation.
