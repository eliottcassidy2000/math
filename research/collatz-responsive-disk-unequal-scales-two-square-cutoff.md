# Unequal endpoint scales: exact first veto for two affine square reads

Extend the [responsive-disk stopping rule](https://github.com/eliottcassidy2000/math/blob/3bd451e81bc32f6baf2854981adca7573fe0a7da/research/collatz-responsive-disk-two-square-sharp-prime-power-cutoff.md) to slopes carrying different powers of the odd prime p. Suppose T fills a disk containing both roots, of depth s, and the endpoints are p^a U(T−r₁) and p^b V(T−r₂), where U,V are units and a,b≥0. Put h=v_p(r₂−r₁), finite, and let δ=(r₂−r₁)/p^h mod p.

Below h, a joint square is possible exactly if some k∈[s,h) makes both k+a and k+b even and U/V is a square unit. If this fails, the depth-h test is:
- h+a and h+b both even: always possible, by the nonsingular residue conic.
- h+a odd, h+b even: possible exactly when −Vδ is a square mod p. Choose T close to r₁; the second read then has unchanged leading digit −Vδ.
- h+a even, h+b odd: symmetrically, possible exactly when Uδ is a square.
- both odd: impossible.

If both tests fail, the **first rejecting precision is p^(h+max(a,b)+1)**. To see why the larger slope valuation controls the deadline, at precision h+max(a,b) choose the root belonging to the *smaller* slope valuation. That read is zero and the other is still invisible. At the next precision both sides reveal every parity and leading digit used above, so the impossibility is certified. If the roots coincide, their common zero passes every finite modulus; nonzero solutions require equal slope square classes, i.e. matching valuation parity and a square unit ratio. This concerns local behavior and assumes the shared disk is really filled.

Example: p=3, s=h=1, reads t and 3(t−3). The first is odd at separation depth; the other has unit leading residue −1=2. Both pass through 3² by t=0 but fail at 3³. Changing the second read's sign removes the obstruction.

```js
for(const p of [3,5])for(let s=1;s<=2;s++)for(let h=s;h<=2;h++)
for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let U=1;U<p;U++)for(let V=1;V<p;V++)for(const d of [1,p-1]){
 const bit=x=>[...Array(p).keys()].some(j=>(j*j-x)%p===0);
 const low=(a-b)%2===0&&bit(U*V)&&Array.from({length:h-s},(_,i)=>s+i).some(k=>(k+a)%2===0);
 const x=(h+a)%2,y=(h+b)%2;
 const pred=low||(!x&&!y)||(x&&!y&&bit(-V*d))||(!x&&y&&bit(U*d));
 function ok(e){const q=p**e,S=new Uint8Array(q);for(let i=0;i<q;i++)S[i*i%q]=1;
  for(let t=0;t<q;t+=p**s)if(S[p**a*U*t%q]&&S[((p**b*V*(t-d*p**h)%q)+q)%q])return true;
  return false;
 }
 const e=h+Math.max(a,b);if(!ok(e)||ok(e+1)!==pred)throw Error("scale");
}
```
