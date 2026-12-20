# A fifth arm after an even second turn: the exact exceptional hole

[Weil's unequal-turn collision](https://github.com/eliottcassidy2000/math/blob/f667e5e36ddc3bf6dfaa16d371bf755ef44fff8a/research/weil-gilbreath-inert-cutoff-partial-unequal-fifth-arm.md) assumed the second turn K is odd. The same collision works at a prime divisor of **2K+3** when K is even, because its two discriminant shifts only use K². It separates the proper-factor case from a single explicit hole at the exceptional prime.

Use the half-gap word H, followed by the completed up/down turn at J, then the completed up/down turn at even K≥4, then m terms 2,…,m+1 of the fifth arm. H bounds all gaps. In the frame z=8(offset−H−D)+1 with D=J²−1, let E=K²−1. The five arms use discriminants
```
z+8D,  10−z,  z,  8K²+2−z,  z−8E
```
with square-root parameters 2i+1 for i respectively in [0,J], [0,J−1], [1,K], [0,K−1], [1,m]. The separate initial point has z=1−8(H+D). These follow by summing the triangular ramps, with no repeated turn values.

**Proper-factor gate.** If 2K+3 is composite, it has a prime q≡3 mod 4 dividing it, and every such q is ≤(2K+3)/3. If J≥(q+1)/2, the fifth arm must fail once m≥(q−3)/2. Thus the full fifth arm (m=K−1) fails for every J≥(K+3)/3. To see this, modulo q one has 8E=10 and 8K²+2=20. With a=z−10, arm 2 covers all a whose negative is square, including zero. The given prefix of arm 5 covers every nonzero square except a=1. The omitted a=1 has z=11 and the fourth arm covers it with discriminant 9 at i=1. The condition applies to any such inert q, including q=3, where the four completed arms already fail.

**Exceptional prime, first turn J≥K+2.** If q=2K+3 is prime, the full fifth arm m=K−1 is locally admissible at q **if and only if** all three conditions hold:
```
6 and 14 are nonzero nonsquares modulo q;
8J²+6 is a nonzero nonsquare modulo q;
8(H+J²−1)+13 ≠ 0 modulo q.
```
When it passes, there is exactly one omitted discriminant coordinate, z=14.

Indeed arm 2 fills zero and all a with −a square, while arm 5 fills all nonzero squares except a=1 and a=4. Its missing terminal indices K,K+1 have squares 4 and 0. The fourth arm again covers z=11. At z=14 the third and fourth discriminants are 14 and 6. Their truncated odd-square lists omit only {0,1} for arm 3 and {0,4} for arm 4, respectively. Since q≥11 and q≡3 mod 4, neither omits the relevant square for endpoint reasons. Arm 1 fills this residue exactly when its square test passes, since its index range contains [0,(q−1)/2]. The remaining equality is precisely whether the isolated initial point hits z=14. This accounts for every site, including the origin that can otherwise fill the last hole.

For example (J,K,H)=(30,28,30) has sole missed coordinate z=14 at q=59. This is an example for the single prime q, **not** all-prime admissibility or consecutive-prime occurrence. The chart does not address shorter J in the exceptional-prime case.

## Exact replay

```javascript
const mod=(x,p)=>(x%p+p)%p,T=i=>i*(i+1)/2,prim=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
function offsets(J,K,H,m){let L=[0],D=J*J-1,E=K*K-1;
 for(let i=0;i<=J;i++)L.push(H+T(i));
 for(let i=0;i<J;i++)L.push(H+J*J-T(i));
 for(let i=1;i<=K;i++)L.push(H+D+T(i));
 for(let i=0;i<K;i++)L.push(H+D+K*K-T(i));
 for(let i=1;i<=m;i++)L.push(H+D+E+T(i));
 return L;
}
let primeCases=0,otherCases=0,example;
for(let K=4;K<=260;K+=2){
 const Q=2*K+3;
 for(let q=3;q<=Q;q+=4)if(Q%q===0&&prim(q)){
  if(q<Q){for(let J=(q+1)/2;J<=(q+1)/2+4;J++){
   const H=Math.max(J,K),m=(q-3)/2;if(new Set(offsets(J,K,H,m).map(x=>x%q)).size!==q)throw Error([K,q,J]);otherCases++;
  }continue;}
  const R=new Set(Array.from({length:q},(_,i)=>i*i%q));
  for(let J=K+2;J<=K+2+q;J++)for(let h=0;h<5;h++){
   const H=J+h,D=J*J-1,L=offsets(J,K,H,K-1),z=new Set(L.map(x=>mod(8*(x-H-D)+1,q)));
   const expected=!R.has(6%q)&&!R.has(14%q)&&!R.has(mod(8*J*J+6,q))&&mod(8*(H+D)+13,q)!==0;
   if(z.size<q!==expected||(expected&&(z.size!==q-1||z.has(14%q))))throw Error([J,K,H,q]);
   if(expected&&!example)example=[J,K,H,q,14];
   primeCases++;
  }
 }
}

if(primeCases!==63180||otherCases!==480||example.join()!=="30,28,30,59,14")
 throw Error("replay coverage");
```
