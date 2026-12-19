# Bare Pollock target fibers at all powers of 7, 13 and 127

[Littlewood's target check](https://github.com/eliottcassidy2000/math/blob/f66972f07a4c9f6a0656781bff7ebf45d0fb7f0a/research/littlewood-pollock-three-factor-target-congruence.md) gives the same squarefree target-image count for the tetrahedral and octahedral charts. At higher powers the **image counts still agree** when the center need not be a unit, but the fibers do not: the singular extra centers live at **127 for tetrahedral targets and 13 for octahedral targets**. This concerns only the 1:3 chart with Q divisible by the bank, not global representation.

Let f(a)=Aa³+Ba with (A,B)=(28,−4) or (112,8), so the bare target test is f(a)=3N. At p=7 both maps are linear permutations mod 7, with unit derivative. The table lists the number of target classes with j centers mod p, including a=0.

| chart | p | j=0 | j=1 | j=2 | j=3 |
|---|---:|---:|---:|---:|---:|
| tetrahedral | 7 | 0 | 7 | 0 | 0 |
| tetrahedral | 13 | 4 | 7 | 0 | 2 |
| tetrahedral | 127 | 42 | 63 | 2 | 20 |
| octahedral | 7 | 0 | 7 | 0 | 0 |
| octahedral | 13 | 4 | 6 | 2 | 1 |
| octahedral | 127 | 42 | 64 | 0 | 21 |

At the two singular primes a critical residue r is nonzero, 3Ar²+B=0, and its critical target has the regular preimage −2r as well. This follows from f(a)−f(r)=A(a−r)²(a+2r), with f′(−2r)=9Ar² a unit. Thus every nonempty target residue has a regular preimage and its full inverse-image cylinder remains nonempty at every prime power. For arbitrary exponents i,j,k≥1 the full image count modulo 7^i·13^j·127^k is exactly 5355·7^(i−1)·13^(j−1)·127^(k−1) for either solid.

If one requires a unit center, the squarefree count is instead 4032 on the tetrahedral side and 4590 on the octahedral side, multiplied by the same prime-power factor. At any prime where 0 has only the center 0 it is lost; where it has nonzero centers they are regular. For the tetrahedral chart 0 is lost at all three primes; for the octahedral chart it is lost only at 7.

## Exact singular-fiber law

Lift the critical point r uniquely to Z_p by the derivative equation, since 6Ar is a unit. In its local class write a=r+t, t in pZ_p. Then
```
f(r+t)-f(r) = 3Ar t²(1+t/(3r)).
```
The change t ↦ t·sqrt(1+t/(3r)), with the square root congruent to 1 mod p, is bijective mod every p^e on that class. Its power series has unit linear coefficient, or equivalently each digit lift is a shift by the same digit. For a target m in this critical residue, put Δ=(m−f(r))/(3Ar) modulo p^e. The fiber always has the one regular center. The exact number of extra centers is:
- p^floor(e/2) if Δ=0 mod p^e;
- 2p^(v/2) if v=v_p(Δ)<e is even and v≥2 and Δ/p^v is a nonzero square mod p;
- zero otherwise.

Consequently mod p², each critical class has one lifted target with p+1 centers, and p−1 targets with only one. This is a concrete difference between the two solids even though their aggregate allowed-target proportions match. The 7^i,13^j,127^k local counts multiply by CRT.

```js
for(const [A,B,expected,critical] of [
 [28,-4,["0,7,0,0","4,7,0,2","42,63,2,20"],[0,0,2]],
 [112,8,["0,7,0,0","4,6,2,1","42,64,0,21"],[0,2,0]]
]) for(const [i,p] of [7,13,127].entries()){
 const f=a=>A*a*a*a+B*a, mod=(x,q)=>(x%q+q)%q;
 const c=Array(p).fill(0), d=Array(p*p).fill(0);
 for(let a=0;a<p*p;a++){
   if(a<p)c[mod(f(a),p)]++;
   d[mod(f(a),p*p)]++;
 }
 const h=[0,1,2,3].map(j=>c.filter(x=>x===j).length);
 if(String(h)!==expected[i] || d.filter(x=>x===p+1).length!==critical[i])
   throw Error([A,p,h]);
}
```
