# Two extra kernel-only digits and the first bent wedge gate

[The mixed-clock wedge theorem](https://github.com/eliottcassidy2000/math/blob/335fe614a7e85458e39b576ec00b3af7329f1ff8/research/rule90_mixed_clock_deep_finite_lift_exact_wedge_counts_20261214.md) counts a normalized depth-d lift by a fixed outside-image test on its kernel coordinates. Its kernel-only range extends **two more digits** at every prime. The next digit has an explicit correction, which is already nonzero on C₄.

Use the same notation: V=p^(−d)U, b=(p−1)d≥1, write V=Z+S(W) with Z in the integral kernel and S the semilinear right section of σ. Let π be the projection onto the augmentation ideal of O[pG], let π_out=1−π, and set ℓ=r−pd. The in-image equation is W=p^b π(V^p). The same unique contraction exists at any positive normalized precision s=r−d. For
```
1 ≤ ℓ ≤ b+2
```
the outside gate is exactly π_out Z^p=0 mod p^ℓ. In particular the original exact depth-d count M_ℓ·q^(bK₀) remains valid across this larger range. At the next digit ℓ=b+3 the condition becomes
```
π_out [ Z^p + p^(b+2) Z^(p−1) Sπ(Z^p/p) ] ≡ 0 mod p^(b+3).
```
The second summand uses only the residues of Z and Sπ(Z^p/p). This expression refers to the chosen section and labels the same exact retained-solution set through that section.

**Proof.** Since W is divisible by p^b and b≥1, V≡Z mod p. The group is abelian, so Z^p≡σ(Z)=0 mod p. Hence W is divisible by p^(b+1), one digit more than the original contraction argument used. If two ring elements differ by p^j with j≥1, their p-th powers differ by p^(j+1) by the binomial expansion. Therefore V^p≡Z^p mod p^(b+2), giving the larger wedge. Further, W−p^bπ(Z^p) is divisible by p^(2b+2). Substitute the first correction into the linear binomial term pZ^(p−1)S(W). The replacement error has valuation at least 2b+3; all higher binomial terms have valuation at least b+3 even when p=2 and b=1. This gives the formula before projection and proves the new outside test.

**First failing example.** On G=C₄ with J a generator take Z=J²−1, and choose S(J²−1)=J−1. Here Z²=2−2J² is *entirely* inside the image. The correction reduces mod 2 to (1+J²)(1+J), whose odd-rail projection is J+J³. Thus this fixed kernel coordinate passes every static residue test, but the uniquely repaired finite lift fails exactly at the first bent gate ℓ=b+3, for every d≥1. It is the contraction's in-image repair that creates the outside error; no analogue of that phenomenon exists when the Frobenius image contains only the augmentation.

```js
const conv=(x,y)=>{const z=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)z[(i+j)%4]+=x[i]*y[j];return z;};
for(let d=1n;d<=12n;d++){
 const b=d, t=1n<<b, mod=1n<<(2n*b+3n), z=[-1n,0n,1n,0n];
 let v=z.slice();
 for(let i=0;i<6;i++){
  const w=(t*conv(v,v)[2])%mod;
  v=[z[0]-w,w,z[2],0n];
 }
 const w=conv(v,v), mask=(1n<<(b+3n))-1n;
 if((w[1]&mask)!==(1n<<(b+2n))||(w[3]&mask)!==(1n<<(b+2n)))throw Error(d);
}
```

The example is a fixed-coordinate obstruction, not a claim that all possible kernel coordinates fail at that gate. These are finite integral comparisons, not assertions about the prime wall or global descent.
