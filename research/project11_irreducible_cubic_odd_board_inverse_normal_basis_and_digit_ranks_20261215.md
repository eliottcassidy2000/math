# Irreducible cubic odd-board packets: inverse roots form a normal basis

The [quadratic order-nine calculation](https://github.com/eliottcassidy2000/math/blob/cef678994f63b74a66977e3a3e2bdf58e9396ee0/research/odd_board_quadratic_carry_digit_parity_exact_frobenius_rank.md) reads coefficient rank from the nonzero parity classes of actual carry digits. The irreducible cubic branch has an exact three-phase version. This is for the specified odd-board carry, not a model with freely chosen fields, and not a claim about the Lean-selected auxiliary.

## Why the third phase is independent

Let p be odd and let T³+JT−J be irreducible over F_p for J≠0. Let α be a root, and q=α⁻¹. The three conjugates of q have elementary symmetric coefficients **e₁=1, e₂=0, e₃=1/J**. They are a normal basis of F_(p³) over F_p.

- For p≡2 mod 3 the nonfixed summand of Frobenius is irreducible of dimension 2. The trace 1 gives a nonzero fixed part, and q∉F_p gives a nonzero nonfixed part, so the orbit generates all three dimensions.
- For p≡1 mod 3 write q=a+b+c in the Frobenius eigenlines of eigenvalues 1,ω,ω². The trace gives a=1/3. The second symmetric coefficient of the orbit is 3(a²−bc), as follows by expanding the trace of q². Since it vanishes, bc=a²≠0. All three components are nonzero, hence the orbit basis.
- In characteristic 3, (σ−1)²q=Tr(q)=1, but (σ−1)³=0. A nilpotent chain of length three gives the same conclusion.

The zero second symmetric coefficient matters: nonzero trace plus full degree alone would not rule out losing one nontrivial eigenline in the split-character case.

## Return rank and acquisition

From [the resolved cubic coordinate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e1c8a79acf50b98f35683f895a881c0473dcaf90/sources/fermat-odd-board-witt-carry-cubic-orbit-quotient.md), the normalized Witt digits are H_i(J)∈F_p. At the address β/α, dividing the root triple by α gives e₂'=J/α² and e₃'=J/α³, so the normalizing unit is exactly α. The original digit is H_i(J) q^(p^i). Therefore the F_p coefficient rank of *any* digit window is precisely the number of index classes mod 3 with a nonzero H_i. The same count works at each of the six addresses (a different denominator only cyclically shifts the inverse-root basis). All six addresses are on the odd board because their norm is one and p²+p+1 is odd.

At a nonzero packet of rank r, a set of Frobenius copies gives full descent iff it includes r different exponent classes mod 3. With fewer it gives **no** nonzero prime-field witness. Indeed for r=2 any distinct pair of these three phases is a cyclically consecutive pair up to swapping; for r=3 the same applies to a deficient pair and the complete three phases span; for r=1 one phase suffices. Now apply [the consecutive threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb1f8bcd43f2b8338f2c8763b05dfe74c691f416/notes/project11-consecutive-frobenius-descent-threshold-20261215.md). With repeated phases from an ambient extension, survival after f erasures is equivalent to more than f reads lying outside the r−1 largest phase classes. In the cubic field itself r=2 is robust to one erased read with all three copies; r=3 needs all three, so no one-erasure bank exists there. This is improved ordinary rank but stricter address requirements, not failure of the rank calculation.

## Actual digit examples and bounded census

```
p    J    H1 H2 H3 H4 H5 H6     ordinary prefix ranks
13   2     0 12 11  6  0  2      0 1 2 3 3 3   (exact order 183)
17  10     0  4  7 13  2  8      0 1 2 3 3 3   (exact order 307)
67  63    42  0  0 27 12 54      1 1 1 1 2 3
```

Across all 353 irreducible parameters for odd primes p≤97, the first prefix reaching full rank has length 3 in 336 cases, 4 in 7, 5 in 4, and 6 in 6. This **does not** prove a six-digit bound for larger p. In particular p=67,J=63 needs three additional digits after the first three to expose all directions, even though digit one is nonzero. The script checks the normal-basis determinant directly in the inverse-root field and computes the actual scalar Witt recurrence independently by modular polynomial powering. No unbounded prime distribution or Lean membership is inferred.

```js

function mod(x,m){return (x%m+m)%m}
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=mod(a*a,m))if(n&1n)z=mod(z*a,m);return z;}
function pp(p,J,k){
 const P=BigInt(p),j=BigInt(J),m=P**BigInt(k+1);
 function mul(a,b){const c=Array(5).fill(0n);for(let i=0;i<3;i++)for(let l=0;l<3;l++)c[i+l]+=a[i]*b[l];
   for(let r=4;r>=3;r--){c[r-3]+=j*c[r];c[r-2]-=j*c[r];}return c.slice(0,3).map(x=>mod(x,m));}
 function power(n){let a=[0n,1n,0n],z=[1n,0n,0n];for(;n;n>>=1n,a=mul(a,a))if(n&1n)z=mul(z,a);return z;}
 const H=[0n];
 for(let i=1;i<=k;i++){
  const [a,,c]=power(P**BigInt(i));let t=3n*a-2n*j*c;
  for(let l=1;l<i;l++)t-=P**BigInt(l)*pow(H[l],P**BigInt(i-l),m);
  t=mod(t,m);const scale=P**BigInt(i);if(t%scale)throw Error("ghost");H.push(t/scale);
 }
 return H.slice(1).map(x=>Number(x%P));
}
function normal(p,J){
 const P=BigInt(p),o=pow(BigInt(J),P-2n,P);
 function mul(a,b){const c=Array(5).fill(0n);for(let i=0;i<3;i++)for(let l=0;l<3;l++)c[i+l]+=a[i]*b[l];
   for(let r=4;r>=3;r--){c[r-3]+=o*c[r];c[r-1]+=c[r];}return c.slice(0,3).map(x=>mod(x,P));}
 function power(n){let a=[0n,1n,0n],z=[1n,0n,0n];for(;n;n>>=1n,a=mul(a,a))if(n&1n)z=mul(z,a);return z;}
 const q=power(P),Q=power(P*P);return mod(q[2]*Q[0]-q[0]*Q[2],P)!==0n;
}
let cases=0,rows=[],sat={},last=[];
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){
 const hist=[0,0,0,0];
 for(let j=1;j<p;j++){
   if(Array.from({length:p},(_,x)=>x).some(x=>(x*x*x+j*x-j)%p===0)) continue;
   if(!normal(p,j))throw Error("inverse basis");
   cases++;
   const H=pp(p,j,6), steps=H.map((_,k)=>new Set(H.slice(0,k+1).flatMap((v,i)=>v?[(i+1)%3]:[])).size);
   hist[steps[5]]++;const cut=steps.indexOf(3)+1;sat[cut]=(sat[cut]??0)+1;if(cut>=6)last.push([p,j,H]);
   if((p===13&&j===2)||(p===17&&j===10)||(p<=23&&steps[5]<3))rows.push([p,j,H,steps]);
 }
 if(hist[1]||hist[2])rows.push(["rank census",p,hist]);
}
console.log({cases,rows,sat,last});

```

## One hidden actual digit can create two false descents

The [projection-before-core obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88c483dd26beebeda02f5a39212a2b8f741ed7e1/notes/project11-projecting-before-frobenius-core-sharp-false-descent.md) is sharp on this carry slice, not just on a freely chosen coefficient packet. At p=13,J=2, take the named actual digits 2,3,4 at one of the order-183 addresses. They have rank three. Any two distinct Frobenius rows span no nonzero prime-field vector, by the consecutive theorem (the two classes are consecutive after rotating and possibly swapping). Forget just digit 4. The visible packet on digits 2,3 has rank two, and the *same* two copies span the whole visible plane. Hence both visible prime-field directions are false: neither has a genuine prime-field lift in that two-row bank. The same example works at p=17,J=10. Adding the third Frobenius phase, or declining to use the visible-plane result as an actual lift, resolves the mismatch. A digit filter and an address erasure do not commute with descent in this example.

## Larger finite census

The [faster root-screen replay](https://github.com/eliottcassidy2000/math/blob/6f8928bc60e08d3c9ad3176e0d42bb7a3dc35e94/04-computation/project11_cubic_odd_board_witt_digit_phase_cutoff_20261215.js) runs through p=809. A reducible parameter J must be x³/(1−x) for a base-field root x≠1, so every reducible J is marked in one pass per p. Of 16,963 irreducible parameters, 16,826 reach all three digit classes by digit 3, another 50 at 4, 41 at 5, and 46 at 6. None first reaches rank three after 6 in this finite range. The upper bound six for arbitrary p is still open here.
