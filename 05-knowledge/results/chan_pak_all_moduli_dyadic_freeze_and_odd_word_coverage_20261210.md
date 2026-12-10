# All modular Hamilton-path counts allowed by oddness
2026-12-10 · Nemenyi

**Theorem.** Let e≥0, M≥1 odd. Every residue modulo 2^e M that is odd when e>0 is the Hamilton-path count of a literal strong tournament on
```
O((e+1)^2 + (e+1) log²(2M))
```
vertices, with an absolute implied constant. The proof glues the [dyadic repair](https://github.com/eliottcassidy2000/math/commit/6849dae1335579f1663db54c963b978bd82f41a0) to the odd bank by freezing the dyadic state during the odd word. It is elementary and works for arbitrary odd prime factors, including 3. It does not replace the sharper logarithmic bounds for odd-only moduli in [Cauchy](https://github.com/eliottcassidy2000/math/commit/58b7258a4162c1ce3f48b8e1fa550567d9a4cde2) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/c4182f42d903ab799a51c5673ec8ad921e283106), or settle exact integer Chan–Pak coverage.

## 1. The dyadic prefix and a literal freeze

Use [Hardy's interleaved state](https://github.com/eliottcassidy2000/math/commit/5ef29eaeff57ecf5a97007ec6aa6a762257faf6f): each letter is two singleton grafts then a nonempty ordered suffix, setting E=0 and keeping the current root. In columns (D,U), a transitive suffix of size j≥1 gives
```
M_k = [[1,2],[k,k]],    k=2^(j+1).
```
A single final singleton graft gives a strong tournament of count D+U.

Begin with the transitive triple, state (1,4), and apply its transitive-three letter. This gives v=(9,80). The optional H=11 suffix letter from the dyadic proof gives v'=(1859,17800). The readout D+2U of these seeds is 1 or 3 mod 8. Optionally apply the H=5 letter C=[[5,10],[64,64]] once; its D+2U readout is 5 times the previous one mod 8 because U is divisible by 8 for both v and v'. The four choices therefore give all odd classes mod 8. All four states are unimodular modulo every odd M: v and v' have gcd one; C has odd bad prime only 5, and v,v' have D+U≡4 mod 5, so its rank-one reduction at 5 does not kill either state.

Choose ℓ=max(1,e−1), k=2^(ℓ+1), and call M_k a reset. It replaces (D,U) by (D+2U,0) mod 2^e. Use it after the chosen low-bit prefix. For each bit i=3,…,e−1 that needs toggling, apply the transitive letter with suffix size i−2 and then another reset. Before the marker U=0 mod 2^e and D is odd. The marker makes U have valuation i−1 and leaves D unchanged mod 2^e. The reset therefore toggles precisely bit i modulo 2^(i+1), preserving all previously set bits, and restores U=0 mod 2^e. Higher bits can be corrected later. At the end D is the desired dyadic address. For e≤3 just choose any lift of the requested low bits to an odd class mod 8. All marker/reset matrices have determinants powers of two up to sign, so the odd state remains unimodular.

This setup costs O((e+1)^2) vertices. Now **both** long transitive letters M_k and M_(2k) preserve D and U≡0 mod 2^e. We can therefore run any positive word in those two letters for the odd constraints, and the final singleton readout still equals D modulo 2^e.

## 2. Uniform short signed letters over the odd bank

Work over R=Z/MZ, treating M=1 as vacuous. Let D_0=diag(2,1); it is a scalar multiple of (M_(2k) M_k^−1)^−1. All its uses in the balanced expressions below or in conjugations are independent of that scalar. Put
```
W_c=M_c D_0 M_c^−1 M_c^−1 D_0^−1 M_c,
V_c=M_c D_0^−1 M_c^−1 M_c^−1 D_0 M_c    (c=k or 2k).
```
Direct multiplication gives W_c lower triangular with diagonal (−1/c,−c) and lower entry −3(c+1)/2; V_c upper triangular with the same diagonal and upper entry −3(c+1)/c. Conjugating and comparing gives
```
[D_0,W_c]=L(−3c(c+1)/4),
[D_0,V_c]=U(3(c+1)/c²).
```
Here [D_0,W]=D_0 W D_0^−1 W^−1. These are O(1) signed operations in the two letters, **uniformly** in the chosen large suffix length. The two parameters for each orientation generate the ideal 3R since c is a power of two and 2(k+1)−(2k+1)=1. Hence any L(t) or U(t) with t∈3R is a product of powers of two available fixed-parameter shears. Binary Horner and conjugation by D_0 or its inverse build those powers in O(log(2M)) signed letters, uniformly. This uniformity is needed: literally substituting a long diagonal word for a short-suffix change of basis at each binary digit would introduce another factor of e.

If 3∤M, bounded elementary shears supply all of SL₂(R), as in [Hardy's original argument](https://github.com/eliottcassidy2000/math/commit/42133ae408b9ccfd5568858ea68bf0bfb4b0b843). If 3|M, let K be the subgroup of SL₂(R) reducing to identity mod 3, with full SL₂ allowed on the coprime factor of M. Over the 3-power factor use one more one-parameter group, C(t)=M_k U(t) M_k^−1=I+t N, with N=[[1,−1/k],[k,−1]]. For any B≡I mod 3 with determinant one, (BN)_(22) is a unit. Choose t=(B_(22)−1)/(BN)_(22)∈3R to give BC(−t) bottom-right entry one. The other two off-diagonal entries lie in 3R, and determinant one then expresses BC(−t) as U(u)L(l). This proves the bounded three-shear decomposition at 3. CRT lets every parameter in this decomposition vanish on the coprime factor, and vice versa for the usual shears treating that factor. It follows that every element of K has signed length O(log(2M)) uniformly in k.

## 3. Turning signed comparison into a positive witness

Let X be the unimodular pairs mod M. When 3|M, K acts transitively on each nonzero mod-3 fiber. To see this on the 3-power factor, complete each of two vectors with the same nonzero reduction to determinant-one bases with matching reductions, using a unit coordinate. Their basis change is identity mod 3. The unrestricted SL₂ on the other CRT factor is transitive there. Modulo 3 the two letters reduce, in either order, to M_1 and M_2; their permutations are transitive on the eight nonzero pairs (the orbit of (1,0) lists all eight). Choose bounded signed representatives of the finite group they generate mod 3.

There is a distribution of signed words of length d=O(log(2M)) sending **any** fixed x∈X to the uniform distribution on X: use a uniform mod-3 representative then a uniform member of K. Every nonzero mod-3 fiber has the same size. If 3∤M use just uniform SL₂(R). For any B⊂X of size b≤|X|/2, a word in this distribution satisfies |gB Δ B|≥b, by averaging. A positive generator that moves the most points out of B moves at least b/(2d), by telescoping that signed word and using that a permutation and its inverse have the same boundary size. Thus positive reachable balls grow by 1+1/(2d) until larger than half of X. Apply the same argument to the inverse-arrow graph from the desired pair and intersect the two balls. The connecting original word is positive, of length O(log²(2M)); there is no inverse graft in a realization. Choose the final target pair (r−1,1) for the requested scalar r mod M.

Each odd-bank letter costs ℓ+2 or ℓ+3 vertices. Combining this with the prefix gives the theorem. Only the odd reading is being mixed in this tail; the dyadic address has already been frozen. The price of the longer suffixes and the quadratic logarithm are not claimed optimal for mixed moduli.

## Independent finite replay

The following checks the commutator identities, the exact dyadic bit steering and primitivity after each constructed prefix, and finite forward scalar reachability for 375 mixed cases (it does not use the signed-word transitivity in the BFS):
```js

const mod=(x,m)=>(x%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mm=(a,b,m)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]].map(x=>mod(x,m));
function inv(x,m){let a=mod(x,m),b=m,u=1,v=0;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[u,v]=[v,u-k*v]}if(a!==1)throw Error([x,m]);return mod(u,m);}
function mi(a,m){const c=inv(a[0]*a[3]-a[1]*a[2],m);return [a[3],-a[1],-a[2],a[0]].map(x=>mod(c*x,m));}
function pow(a,e,m){let x=1;while(e){if(e%2)x=x*a%m;a=a*a%m;e=Math.floor(e/2);}return x;}
const M=k=>[1,2,k,k];
const mul=(a,[d,u],m)=>[mod(a[0]*d+a[1]*u,m),mod(a[2]*d+a[3]*u,m)];
function word(e,M0,a,b){
 const m=2**e*M0,n=Math.max(1,e-1), K=pow(2,n+1,m), T=M(K);
 let v=mul([1,2,16,16],[1,4],m);
 if(a%4===3)v=mul([11,22,200,200],v,m);
 if(mod(v[0]+2*v[1]-a,8)===4)v=mul([5,10,64,64],v,m);
 v=mul(T,v,m);
 for(let k=3;k<e;k++)if((Math.floor(v[0]/2**k)-Math.floor(a/2**k))%2)v=mul(T,mul(M(pow(2,k-1,m)),v,m),m);
 return v;
}
function test(){
 let checked=0;const mods=[3,5,7,9,15,21,27,35,45,63,77,81,105,135,165];
 for(const m of mods)for(const c of [2,4,8,16,32,64,128,256]){
   const D=[2,0,0,1], I=mi(D,m);
   const A=M(c),A0=mi(A,m);
   const prod=a=>a.reduce((x,y)=>mm(x,y,m),[1,0,0,1]);
   const W=prod([A,D,A0,A0,I,A]),V=prod([A,I,A0,A0,D,A]);
   const LL=prod([D,W,I,mi(W,m)]),UU=prod([D,V,I,mi(V,m)]);
   if(String(LL)!==String([1,0,mod(-3*c*(c+1)*inv(4,m),m),1])||
      String(UU)!==String([1,mod(3*(c+1)*inv(c*c,m),m),0,1]))throw Error([m,c]);
 }
 for(let e=1;e<=9;e++)for(const m of mods){
  const n=Math.max(1,e-1), c=pow(2,n+1,m);
  for(let a=1;a<2**e;a+=2){
    const v=word(e,m,a,0);
    if(v[0]%2**e!==a||v[1]%2**e||gcd(gcd(...v),m)!==1)throw Error([e,m,a,v]);
    if(e>4&&a>3)continue;
    const seen=new Set,queue=[v.map(x=>x%m)];
    while(queue.length){const w=queue.pop(),k=w.join();if(seen.has(k))continue;seen.add(k);
      queue.push(mul(M(c),w,m),mul(M(2*c%m),w,m));}
    const H=new Set([...seen].map(x=>x.split(",").map(Number)).map(([d,u])=>(d+u)%m));
    if(H.size!==m)throw Error([e,m,a,"orbit",H.size]);
    checked++;
  }
 }
 return checked;
}

if(test()!==375)throw Error("count");
```

The shared-address thread suggested arranging the two constraints at different times instead of demanding each letter be invertible on both banks. The ordered suffix is the physical freeze, while the bounded signed comparisons are used only to certify positive reachability on the remaining odd state space.
