# Pairwise zero phases in the uniform-return clocks

The [three-clock gcd](https://github.com/eliottcassidy2000/math/blob/243ebf710dacb0df491e932e76c90b957eed3670/research/chan-pak-uniform-return-exact-common-gcd.md) only sees primes dividing the determinant of the seed matrix. **Pairwise** overlap behaves differently. At every maximal-period irreducible prime p≡2 mod 3 outside the determinant, each pair of normalized clocks shares exactly one zero phase mod M=p²+p+1, and the three phases are distinct. Exactly (p−1)² phases avoid all three clocks' zeros. This exact statement is prime-local, not a simultaneous prime-attainment result.

Write the three reads as e₁C^(s−2)V, with C the tribonacci companion and V the seed matrix from the gcd proof. As in the [projective root argument](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md), e₁C^j visits each projective row exactly once under the stated hypotheses. Invertible V sends the zero locus of each clock to a different coordinate line, the three pairwise intersections to the three different coordinate points, and leaves no triple intersection. The avoidance count is therefore (p−1)^3/(p−1).

Write C^M=I+pD mod p². If D is nonzero (as an endomorphism of the field), it is nonscalar: det C=1 gives trace(D)=0, and p≠3. For a pair of vanishing reads at a given base phase s, the derivatives are e₁C^(s−2)D applied to the same two seed columns. Those derivatives cannot **both** vanish, since the common annihilator of the two columns has dimension one and a nonscalar field multiplier has no eigenline over F_p. Therefore at most one residue t mod p lifts a common phase s+tM to two zeros mod p². Explicitly, the constant read divided by p and the derivative are two vectors in F_p²; a lift exists iff their 2×2 determinant is zero, and then the lift digit is unique.

## A pair survives two extra digits at five

For normalized clocks II, IP, PP, the first common phases mod 31 at five are II–IP: 0; II–PP: 28; IP–PP: 3. Only II–IP lifts to 25, at s≡0 mod 155. It lifts once more, at s≡155 mod 775, and never to 625. Thus the exact valuation of the pairwise gcd at five is 3 at s≡155 mod 775, otherwise 2 at s≡0 mod 155, otherwise 1 at s≡0 mod 31, and zero elsewhere. For the other two pairs their single mod-5 phases have valuation exactly one. The triple gcd never sees any of these five-divisibilities. For p=23,59,71,89 the three first pairwise intersections all die mod p².

```js
const V=[[81281,82467,83673],[95481,97335,99225],[190337,193995,197721]];
const pairs=[[0,1],[0,2],[1,2]];
function step(w,q){
  return [w[1],w[2],w[0].map((x,j)=>(x+w[1][j]+w[2][j])%q)];
}
function scan(p,k){
  const q=p**k,M=(p*p+p+1)*p**(k-1);
  let w=V.map(r=>r.map(x=>x%q)),initial=JSON.stringify(w),out=[[],[],[]];
  for(let s=2;s<M+2;s++){
    pairs.forEach(([a,b],j)=>{if(w[0][a]===0&&w[0][b]===0)out[j].push(s%M)});
    w=step(w,q);
  }
  if(JSON.stringify(w)!==initial)throw Error([p,k,"period"]);
  return out;
}
const exact=[[[0],[28],[3]],[[0],[],[]],[[155],[],[]],[[],[],[]]];
for(let k=1;k<=4;k++)if(JSON.stringify(scan(5,k))!==JSON.stringify(exact[k-1]))throw Error(k);
for(const p of [23,59,71,89])if(scan(p,2).some(x=>x.length))throw Error(p);
```

The two-read failure mode is a rank distinction: adjoining the third seed makes the common vanishing test impossible outside the determinant, whereas the pair alone can still lift. It is not valid to use the triple gcd cap as a pairwise cap.
