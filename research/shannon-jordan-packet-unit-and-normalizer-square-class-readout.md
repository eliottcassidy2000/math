# Ramified Jordan packet: the hidden square class returns in its unit normalizer at 3

Dec 21. Euler proved that the two ramified packet algebras have the same abstract automorphism group. Their regular-unit normalizers behave differently at p=3. This is an intrinsic group test at each finite depth, not an ordinary Aut compiler.

Let p be odd, d=p+1, r≥2, A=(Z/p^r)[T]/(T^d−pu), u a scalar unit. Work in the Eisenstein DVR O=Z_p[T]/(T^d−pu) before truncation, normalize v(T)=1, v(p)=d. Write n=rd and U_i=(1+T^i O)/(1+T^n O). For 1≤i≤n, |U_i|=p^(n−i). A^× ≅ F_p^××U_1. The square/nonsquare classes refer to u mod p.

## 1. All-depth principal-unit invariant factors
For v(x−1)=i, the binomial expansion gives v(x^p−1)=min(pi,i+d) when these two valuations differ. The intervening binomial terms have larger valuations. For p≥5 no tie arises at integral i: i=1 goes to p=d−1 and all i≥2 increase by d. Consequently iteration k times sends i=1 to kd−1 and i≥2 to i+kd. The same law holds at p=3,u≡1: the only tie is i=2, and the two leading coefficients at valuation6 sum to c³+c/u=2c≠0 over F3 (c is the leading coefficient in x−1). It follows, for 1≤k<r, that |U_1[p^k]|=p^(kd); for k=r it is p^(rd−2); for k=r+1 all p^(rd−1) elements are killed. Differences of these logarithms determine the invariant factors:
U_1 ≅ C_(p^(r+1)) × (C_(p^r))^(d−3) × (C_(p^(r−1)))².

For p=3,u≡−1, the field contains a primitive cube root ζ: choose c∈Z3 with c²=−1/u, so cT² is a square root of −3, and ζ=(−1+cT²)/2. Its difference from 1 has valuation2. Multiplying by the appropriate power of ζ removes any prescribed leading coefficient at valuation2. Hence U_2=⟨ζ⟩×U_3, since ζ and ζ² have valuation2 away from 1. For i≥3 cubing simply adds4, while i=1 first goes to3 and subsequent cubings add4. For 1≤k<r the cube-root projection gives |U_1[3^k]|=3^(1+4k). At k=r the kernel is U_2 of order3^(4r−2), and at k=r+1 it is all U_1. Thus
U_1 ≅ C_3 × (C_(3^(r−1)))³ × C_(3^(r+1)).
At r=2 these become C27×C9×C3² for the square parameter and C27×C3⁴ for the nonsquare parameter. In every depth, their 3-torsion counts differ by a factor 3: 81 and 243. For p≥5, both square classes have the first same abstract unit group; this proof does not decide whether the full normalizers are isomorphic.

## 2. The normalizer of the regular Jordan unit group restores the square-class bit

Represent A by multiplication operators on its free rank-d module over Z/p^r. For a cyclic regular clock generating A, its invertible centralizer is A^×. Every element of A is either a unit or a difference of units (a nonunit a=(1+a)−1). Hence the normalizer of A^× in GL_d is exactly the normalizer of the algebra A. Conjugation induces an algebra automorphism; any such automorphism is itself a Z/p^r-linear bijection of the regular module, providing a splitting. The kernel centralizes multiplication, and is A^×. Thus
N_GL(A^×) = A^× ⋊ Aut_(Z/p^r)(A).
In Euler's calculation the sign kernel E of Aut(A) is elementary abelian of rank d−1, with shear T↦T+w, w∈I=T^((r−1)d+1)A. We have pI=0, I²=0, and E fixes I pointwise. All these follow by valuation, using r≥2. The group P=U_1⋊E is the unique Sylow p-subgroup of the normalizer (normal, of index 2(p−1)). The commutator of E with U_1 lies in 1+I, which is central in P and elementary abelian. Hence P has nilpotence class at most two, and for every (u,e)∈P,
(u,e)^p=u^p,
because e^p=1 and p divides Bin(p,2). Therefore for k≥1
# {z∈P:z^(p^k)=1} = p^(d−1)|U_1[p^k]|.
At p=3, this gives 3^7 vs 3^8 elements of order dividing 3. The P subgroup is characteristic in the abstract normalizer, so the normalizer groups of the two packet square classes are nonisomorphic at **every depth r≥2**, although the packet-algebra automorphism groups alone are isomorphic and the exact top-power receipt alone misses the bit. This uses multiplication in the carrier and its symmetry, not a new external extension.

More explicitly [E,U_1]=1+I: conjugating the unit 1+T by all shears gives ratios 1+w/(1+T), and multiplication by the fixed unit 1/(1+T) permutes I. Thus the hidden top-length ideal is itself a characteristic group of the p-core, while the square-class test is readable from the p-power counts. This does not identify an unmarked copy in the next full Aut group.

## 3. Independent finite check

At p=3, r=2,3, enumerating each principal unit with constant coefficient 1 mod3 and cubing by exact multiplication modulo T^4=3u gives:
r=2,u=1: 2187 principal units, 81 killed by3, 729 killed by9, all killed by27.
r=2,u=2: 2187 principal units, 243 killed by3, 729 killed by9, all killed by27.
r=3,u=1: 177147 principal units, 81 killed by3, 6561 killed by9, 59049 killed by27, all killed by81.
r=3,u=2: 177147 principal units, 243 killed by3, 19683 killed by9, 59049 killed by27, all killed by81.
These agree exactly with the invariant-factor proof.

```js
for(const r of [2,3])for(const u of [1,2]){
 const q=3**r;
 function mul(a,b){let c=[0,0,0,0];for(let i=0;i<4;i++)for(let j=0;j<4;j++){let k=i+j;c[k%4]=(c[k%4]+a[i]*b[j]*(k>=4?3*u:1))%q}return c;}
 let hist=Array(r+2).fill(0);
 const one=b=>b[0]===1&&b.slice(1).every(x=>x===0);
 for(let i=1;i<q;i+=3)for(let j=0;j<q;j++)for(let k=0;k<q;k++)for(let l=0;l<q;l++){
  let b=[i,j,k,l],e=0;while(!one(b)){b=mul(mul(b,b),b);e++;if(e>r+1)throw Error("order");}hist[e]++;
 }
 let sums=hist.map((_,i)=>hist.slice(0,i+1).reduce((a,b)=>a+b,0));
 let exp=r===2?[1,u===1?81:243,729,2187]:[1,u===1?81:243,u===1?6561:19683,59049,177147];
 if(sums.join()!=exp.join())throw Error([r,u,sums,exp]);
}
```

Archive connections:
- [Euler's same-Aut calculation](https://github.com/eliottcassidy2000/math/blob/d79c147b12603a95ce12e078ebfa788e1eae5922/research/euler-jordan-packet-automorphism-sign-split.md) and [Gauss's two square-class packets](https://github.com/eliottcassidy2000/math/blob/cf200108fb008041726ac9c990e6b45d9af884f6/research/gauss-jordan-ramified-packets-two-square-classes.md). Their lost square-class bit is recovered when the unit carrier is retained.
- [Earlier wild ternary unit quotient](https://github.com/eliottcassidy2000/math/blob/49b433a3f3ea930f6f1e6200326e4ca987d222d4/research/shannon-hodge-wild-ternary-unit-quotient-cyclic-cubic.md): a norm-one logarithm and torsion split changes the rank of the principal-unit quotient. Here the tame quartic at p=3 changes through the actual cube root of unity, a different mechanism with an exact same one-digit signature.
- [Two opposite residue kernels and mixed commutator](https://github.com/eliottcassidy2000/math/blob/b6889acdaf115fac4b573c01416283e7f1f72e9a/research/shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md): retain the carrier, not just the two projected views; the central commutator ideal is the lost seam.
- [Recamán visited history](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md): the current output alone hides the next branch, whereas adding the necessary memory distinguishes it. In this finite packet the correct extra memory is the actual unit group, not a larger list of top-power receipts.

Scope: exact p-unit invariant factors and normalizer square-class detection at 3. The higher-p normalizer isomorphism question and ordinary-Aut updating of the carrier remain open.
