# The larger Grassmann chart wins mod p and loses at higher precision

Let q=p^f, 1≤k<d/2, l=d−k, and let H=F_q^r be the additive group of r independent common-image transvection directions, with 2≤r≤d−1. Mark those directions in one frame. For the integer group-sum operator N_H=Σ_(h∈H)P_h on each permutation chart, write I_t(a) for log_p of its image size on (Z/p^a)^{Gr(t,d)}. The [finite modular-rank calculation](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md) sees the first free orbits. There is a **single reversal** in I_l(a)−I_k(a): it is strictly positive at the first nonzero depth, strictly negative for all a≥fr, and can cross zero only once (allowing intervening zeros). If r>l, both are zero up through a=f(r−l). This is an image-size comparison over a finite ring, not a claim that a rank over that ring has changed meaning.

## Exact integral blocks

On an orbit of size q^j the norm is q^(r−j) times the all-ones matrix. Unimodular row and column differences give just one nonzero Smith entry p^(f(r−j)) from that orbit. Let A_j(t) count these orbits. With D=d−1−r and Gaussian binomial notation, the graph-of-functional computation in the cited norm result gives
$$
 A_j(t)=\binom{r}{j}_q\binom{D}{t-j}_q q^{t-j+j(D-t+j)}
 \; + \; \mathbf 1_{j=0}\binom{d-1}{t-1}_q .
$$
An out-of-range binomial means the entire term vanishes. The added j=0 term is for the planes containing the common image line. In particular the full p-primary nonzero Smith spectrum is explicit, and
$$
 I_t(a)=\sum_j A_j(t)\max(0,a-f(r-j)).
$$

## Three signs in the stabilizer spectrum

Put δ_j=A_j(l)−A_j(k) and m=min(r,l). For 1≤j<r and j≤k, δ_j≤0. To check this, if the larger-plane term is nonzero then the smaller is too. Set s=k−j, b=l−k>0, C=2j−r−1. By Gaussian symmetry the quotient of the Gaussian factors is [D choose s+C]_q/[D choose s]_q. If C≤0 then this is at most one: s+C=D−(s+b) and s is at least as close to D/2 as s+b. The other factor q^(b(1−j)) is at most one. If C>0 the full quotient is
$$
 q^{b(j-r)} \prod_{i=s+1}^{s+C}\frac{1-q^{-(i+b)}}{1-q^{-i}}.
$$
Rewrite this product as ∏_(u=1)^b (1−q^−(s+C+u))/(1−q^−(s+u)). It is strictly less than (q/(q−1))^b≤q^b, so the full quotient is less than one. If j>k only the larger chart contributes. At j=r≤k the same displayed quotient has power factor one and all product factors exceed one. In every case δ_m>0.

Both charts have equally many planes, and they have equally many H-orbits. For the latter, each group element has the same fixed count on the two charts: under annihilators the action is contragredient, and each transvection is similar to its inverse transpose. Burnside then averages equal fixed counts. Consequently
$$
 \sum_j \delta_j=0,\qquad \sum_j q^j\delta_j=0.
$$
We must have δ_0>0. Otherwise every negative entry would come before every positive entry (the sign comparison above), making the two equalities incompatible: multiplying by q^j gives strictly more weight to the positive entries. There is therefore a nonempty negative band between low and high positive entries, with zeros allowed within and between the bands.

## Why increasing precision reverses the comparison

The increment of Δ(a)=I_l(a)−I_k(a) from a−1 to a is the tail Σ_(j: f(r−j)<a)δ_j. As a grows, it starts zero, collects positive high entries, then nonpositive middle entries until it reaches −δ_0<0, and finally adds δ_0 to return to zero. Thus Δ starts strictly positive when the first blocks appear, then can change from positive to negative at most once.

For a≥fr, the exact expression reduces to the constant f·Σ_j jδ_j. It is negative: on the variable x=q^j the function log_q x is strictly concave. Draw a secant with endpoints between the negative band and the positives on each side. The logarithm lies above that secant at every negative entry and below it at every positive entry. Multiplying by the signed entries makes all the corresponding differences negative; the secant itself has total zero by the two equalities. This proves the reversal and rules out a second crossing.

## Binary example and bridge

For d=6,k=2,l=4,r=2,q=2, the two charts have (A_0,A_1,A_2)=(59,168,64) and (155,24,112), respectively. Their norm-image exponents mod 2 are 64 and 112. **Mod 4 they are 296 and 248**. At every later precision the larger chart stays exactly 48 bits behind. The two distinct reads are the number of free H-orbits and the summed p-adic thickness of the nonzero invariant factors, not merely an alternative normalization of rank.

Compare the [marked Fano seam](https://github.com/eliottcassidy2000/abstract-structures/blob/1985e0d265d76152cd74143af5499206c259ccdf/abstract-concepts/fano-modular-joint-return-rank-and-shared-seam.md) and the [prime-power repeated-forest rule](https://github.com/eliottcassidy2000/math/blob/5543c9b6dd87771d473f8cecd279bcdb617eae20/research/erdos600_repeated_forest_prime_power_score_counts_20261214.md). The norm here weights a block by the size of a **stabilizer**, whereas the repetition count kills an orbit by its **length**. They impose complementary precision thresholds, not identical observables. The arithmetic application still requires a common frame; this is not an absolute-shtuka realization.

The following arithmetic replay checked 1,355 parameter settings and 16,601 precision levels. It tests the explicit orbit formula and sign structure; the general proof above is independent of the finite sweep.

```javascript
function audit(){
 let cases=0,precision=0,examples=[];
 for(const [p,f] of [[2n,1],[3n,1],[2n,2],[5n,1],[2n,3]]){
  const q=p**BigInt(f),P=e=>q**BigInt(e);
  function G(n,k){
   if(k<0||k>n)return 0n;
   let a=1n,b=1n;
   for(let i=0;i<k;i++){a*=P(n-i)-1n;b*=P(k-i)-1n;}
   return a/b;
  }
  for(let d=3;d<=13;d++)for(let k=1;2*k<d;k++)for(let r=2;r<d;r++){
   const l=d-k,D=d-1-r;
   const A=(t,j)=>(j<=t&&t-j<=D? G(r,j)*G(D,t-j)*P(t-j+j*(D-t+j)):0n)+(j===0?G(d-1,t-1):0n);
   const delta=Array.from({length:r+1},(_,j)=>A(l,j)-A(k,j));
   const S=(a,w)=>a.reduce((s,x,j)=>s+w(j)*x,0n);
   if(S(delta,j=>1n)||S(delta,P)||delta[0]<=0n||delta[Math.min(r,l)]<=0n)throw Error("orbit moments");
   for(let j=1;j<r;j++)if(j<=k?delta[j]>0n:delta[j]<0n)throw Error("wrong band");
   let neg=false,last=0n;
   for(let t=1;t<=f*r+3;t++){
    const z=S(delta,j=>BigInt(Math.max(0,t-f*(r-j))));
    if(t===1+f*(r-Math.min(r,l))&&z<=0n||neg&&z>0n||t===f*r+3&&z>=0n)throw Error(JSON.stringify({p:String(p),f,d,k,r,t,z:String(z),delta:delta.map(String)}));
    if(z<0n)neg=true;
    precision++;last=z;
    if(d===6&&k===2&&r===2&&q===2n)examples.push(z.toString());
   }
   cases++;
  }
 }
 return {cases,precision,examples};
}
console.log(audit());
```
