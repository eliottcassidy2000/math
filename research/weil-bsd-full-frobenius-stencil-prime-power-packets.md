# The full ordinary Frobenius stencil splits at prime-power exponents

[Heraclitus's third-coordinate result](https://github.com/eliottcassidy2000/math/blob/61740049f55d06ababa60848f0c3f8f946094102/research/heraclitus-bsd-two-monomial-sector-smith-residue-packets.md) computes intrinsic Smith packets for one factor. The full normalized stencil has a different split: at finite precision and a prime-power exponent it splits by **three independent named residues**.

Let (M=U-F-pH-H^p) on the box with (U^A=F^B=H^C=0) over the p-adic integers. For (r\ge0), (1\le s\le r+1), and (d=p^{r-s+1}), the following congruence holds before taking the box quotient:

    M^(p^r) ≡ (U^d − F^d − H^(pd))^(p^(s−1))  (mod p^s).

Indeed the inner p-power (M^d) reduces to (U^d-F^d-H^{pd}) by characteristic-p Frobenius. If x≡y mod p^a with a≥1, then x^p≡y^p mod p^(a+1), directly by the binomial theorem (including p=2). Iterating s−1 times gives the claim.

Fix residues i mod d, j mod d, h mod pd represented within the box. Map its named monomials to a reduced box by dividing their offsets from (i,j,h) by (d,d,pd), respectively. The reduced side lengths are 1+floor((A−1−i)/d), 1+floor((B−1−j)/d), 1+floor((C−1−h)/(pd)), and the block is exactly multiplication by (X−Y−Z)^(p^(s−1)) modulo p^s. Thus the Smith exponents truncated at s are the multiset union from these reduced boxes. Along each axis the lengths differ by at most one, so there are at most eight block types, with multiplicities from the three remainder counts. This is a conjugation on the named ordinary basis, not just a count of surviving coefficients. The same split works for any additional positive multiple of the exponent, by raising both sides.

At the first extra digit (s=2, r≥1), assume A,B≤p^r and C≤p^(r+1), so the reduction modulo p is zero. Write a=floor((A−1)/d), b=floor((B−1)/d), c=floor((C−1)/(pd)); each lies in [0,p−1]. The reduced operator is nonzero modulo p² exactly when a+b+c≥p. In that case there is a retained monomial of total degree p, every multiplicity index is <p, and its multinomial coefficient has valuation exactly one. If the sum is smaller no degree-p monomial fits. For p=3, r=2 and box (7,4,10), the three survivors have exponents (6,3,0), (6,0,9), (3,3,9); multiplying by the divided stencil modulo 3 has rank 14. Every isolated pure-power factor is zero at the same precision. A split cannot simply be asserted at the next precision: with U=F=0, the term using one copy of pH in (pH+H^p)^(p^r) has valuation exactly r+1, at H-degree p^(r+1)−p+1. It is missing from pure H^(p^(r+1)) and proves that the congruence can fail modulo p^(r+2).

**Three archive probes.** The [signed Collatz coincidence seams](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) retain named rows when dividing scale: here the three remainder labels are retained before reducing the widths. The [Witt long-jet collision](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/project11_long_jet_first_product_collision_two_repairs_prime19.md) shows why the first omitted coefficient is an exact precision witness, not a claim that tails are negligible at all precisions. The [Paley trace erasure model](https://github.com/eliottcassidy2000/math/blob/19121b25b78d3273e07dcd012cac430e89f2b7d5/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) distinguishes intrinsic counts from named readout; the rank-14 example likewise cannot be read from separate axis profiles.

**BSD scope.** The [December 19 rank manuscript](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex) uses ordinary jet replacement for local checks. This computes the full ordinary multiplier only in the indicated prime-power regime and on the given box. It does not identify the actual mixed-family comparison maps, establish the reduced endpoint embedding, or verify rank equality.

## Exact replay

The following checks 1,608 coefficient identities by independent sparse convolutions and computes the rank-14 fixture.

```js
const mod=(x,m)=>(x%m+m)%m;
function power(p,r,s,A,B,C,small){
 const m=BigInt(p)**BigInt(s), d=p**(r-s+1);
 const moves=small?[[d,0,0,1],[0,d,0,-1],[0,0,p*d,-1]]:[[1,0,0,1],[0,1,0,-1],[0,0,1,-p],[0,0,p,-1]];
 let cur=new Map([[0,1n]]);
 for(let k=0;k<(small?p**(s-1):p**r);k++){
 const next=new Map();
 for(const [key,v] of cur){
  const x=key%A, y=Math.floor(key/A)%B, z=Math.floor(key/(A*B));
  for(const [i,j,h,w] of moves)if(x+i<A&&y+j<B&&z+h<C){
    const t=key+i+A*j+A*B*h, u=mod((next.get(t)||0n)+BigInt(w)*v,m);
    if(u)next.set(t,u);else next.delete(t);
  }
 }cur=next;
 }return cur;
}
function rankFirst(p,r,A,B,C){
 const t=power(p,r,2,A,B,C,false),D=A*B*C, piv=new Map();
 if([...t.values()].some(x=>x%BigInt(p)!==0n))throw Error('nonzero first layer');
 for(let j=0;j<D;j++){
  let a=new Int32Array(D);const x=j%A,y=Math.floor(j/A)%B,z=Math.floor(j/(A*B));
  for(const [k,v] of t)if(x+k%A<A&&y+Math.floor(k/A)%B<B&&z+Math.floor(k/(A*B))<C)a[j+k]=Number(v/BigInt(p));
  for(let i=0;i<D;i++)if(a[i]){
    if(!piv.has(i)){let inv=1;while(inv*a[i]%p!==1)inv++;for(let h=i;h<D;h++)a[h]=a[h]*inv%p;piv.set(i,a);break}
    const b=piv.get(i),c=a[i];for(let h=i;h<D;h++)a[h]=mod(a[h]-c*b[h],p);
  }
 }return [t.size,piv.size];
}
let checks=0;
for(const p of [2,3,5,7])for(let r=0;p**r<=150;r++)for(let s=1;s<=r+1;s++)for(let z=0;z<24;z++){
 const A=1+(z*13+r*7+s)%22,B=1+(z*11+r+s*3)%19,C=1+(z*23+r*3+s*7)%35;
 const a=power(p,r,s,A,B,C,false),b=power(p,r,s,A,B,C,true);
 if(a.size!==b.size||[...a].some(([k,v])=>b.get(k)!==v))throw Error([p,r,s,A,B,C]);checks++;
}
console.log(checks,rankFirst(3,2,7,4,10));
```
