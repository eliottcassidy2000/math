# Exact size holes after saturating rational Frobenius marks

The [ordered-mark coefficient](https://github.com/eliottcassidy2000/math/blob/68d7d51f00589c997fb2cbecf51c789092cbab9c/research/projective_frobenius_many_ordered_marks_exact_and_residue_saturation_20261214.md) separates marked charts from unmarked Frobenius-stable classes. After all rational sites are marked, the gcd of the remaining cycle lengths is 1 if the extension degree has two prime factors. This does **not** say all interior sizes are possible when the base field is fixed and the degree varies: entire residue classes can be missing due to the finite supply of the shorter cycle. The degree-six extension over F₂ already gives an example.

Let the base field have size s, and let u=s+1−r be the number of rational sites left unmarked, with r≥3 (thus u≤s−2). Measuring **extra points** beyond the marks, the support of the fixed marked-class coefficient is the set of bounded sums of cycle lengths, since the normalized chart is unique. The order and choice of the rational labels only multiply positive coefficients; this does not count unmarked twist classes.

## Semiprime degree: exact compressed support

Take degree pℓ with distinct primes p<ℓ. The remaining non-singleton cycle counts, from the subfield tower, are

    A=(s^p−s)/p,  B=(s^ℓ−s)/ℓ,  C=(s^(pℓ)−s^p−s^ℓ+s)/(pℓ).

Put D=B+pC. Then the possible extra sizes are exactly

    j+p i+ℓ v,  0≤j≤u, 0≤i≤A, 0≤v≤D.

Indeed for each number k of length-pℓ cycles the choices of length-ℓ cycles give an interval [pk,pk+B] in units ℓ. Since B≥p−1, these intervals are gapless and give [0,D]. To check the inequality, 2^ℓ−2≥ℓ(ℓ−1) for ℓ≥3 by induction, and s^ℓ−s increases with s≥2.

At saturation u=0, put L=pA+ℓD. For each i₀=0,…,min(A,ℓ−1), exactly one residue p i₀ mod ℓ is supported, and within it the achievable sizes are
```
p i₀ + ℓ[0, D + p floor((A−i₀)/ℓ)].
```
This compresses the representations i=i₀+kℓ, again using D≥p−1 to glue the resulting intervals.

* If A<ℓ−1, exactly ℓ−A−1 whole residues are absent, and the number of allowed extra sizes is (A+1)(D+1).
* If A≥ℓ−1, every residue occurs. Let F=pℓ−p−ℓ. The sharp central interval is [F+1,L−F−1]; F and L−F are impossible. In each residue the smallest representable integer is p i₀. The largest nonrepresentable integer below its minimum, maximized over residues, is p(ℓ−1)−ℓ=F. Reflect around L for the upper edge. The total number of missing sizes is (p−1)(ℓ−1), also obtained by summing the residue-interval lengths; no asymptotic is used.

For partial saturation, let R={pi mod ℓ:0≤i≤A}. The allowed residues are exactly R+[0,u]. All allowed residues are realized throughout the common interior interval [pA+u,ℓD] wherever it is nonempty: for any residue choose an offset j+pi in [0,pA+u], then subtract it and check 0≤v≤D. The minimum number of unmarked singleton sites needed to eliminate whole missing residues is the largest forward cyclic gap of R, minus one (if R is a singleton its gap is ℓ). If this exceeds s−2 one cannot repair the residue support while retaining three ordered rational marks.

Example: in F₆₄ over F₂ (degree 6), all three rational points are marked, A=1,B=2,C=9, and possible extra sizes are precisely 0 or 2 modulo 3 inside [0,62]. The 21 sizes congruent to 1 are forbidden even though gcd(2,3,6)=1. More drastically, fix the base size s and p and send ℓ through larger primes. Even with r=3, the fraction of extra sizes that can occur is at most (A+1)(s−1)/ℓ+o(1) and tends to zero, since the available residues mod ℓ are uniformly bounded in number. This does not contradict the earlier asymptotic at fixed degree and growing s.

## Prime-power degree: gcd really is sufficient at saturation

Take degree p^a. For each j≥1 the number of length-p^j cycles is M_j=(s^(p^j)−s^(p^(j−1)))/p^j. Each M_j≥p−1: at j=1 use 2^p−2≥p(p−1), and at j≥2 use d=p^j≥4 and 2^d−2^(d/2)≥d(d−1), which holds at d=4 and follows for d≥5 from exponential growth (for example 2^(d/2)≤2^(d−2) and 3·2^(d−2)≥d(d−1)). Divide all non-singleton lengths by p. Their lengths 1,p,… are now bounded coin denominations with at least p−1 copies of each lower denomination. Each succeeding value can be added without creating a gap: the preceding value already supplies a covered interval of length at least (p−1)p^(j−2)=p^(j−1)−p^(j−2), and the cumulative contributions of *all* previous lengths are at least p^(j−1)−1. Induction therefore gives every multiple of p between 0 and the total nonrational capacity. If u rational sites remain unmarked, the support is exactly the union of translates by 0,…,u of that full progression. In particular p−1 singletons are necessary and sufficient to fill its residues.

## What transfers

The atlas card [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separates the aggregate residue from the ordered budgets that generate it. Here this becomes sharp: group generation does not tell us whether a bounded set of usable slots reaches each class. Compare the [Erdős–Straus finite-bank obstruction](https://github.com/eliottcassidy2000/math/blob/3e20ca72caa928d6918895b5fa6a0da38cb4d07f/research/erdos242_transposed_type_ii_arms_and_joint_blind_core_20261214.md): retention of complementary factors matters in the arithmetic problem, whereas the subset-support calculations here are exact positive-coefficient reachability. It is an analogy of the information loss, not a transfer of a proof to #242.

The following independently compares the compressed formula with bounded subset sum (binary subdivision of multiplicities) on 228,175 sizes:
```js
console.log((() => {

let cnt=0;
for(const [s,p,l] of [[2,2,3],[3,2,3],[4,2,3],[5,2,3],[2,2,5],[3,2,5],[2,3,5]]){
 const A=(s**p-s)/p,B=(s**l-s)/l,C=(s**(p*l)-s**p-s**l+s)/(p*l),D=B+p*C,L=p*A+l*D;
 for(let u=0;u<=s-2;u++){
 const obs=new Uint8Array(L+u+1);obs[0]=1;
 for(const [a,c] of [[1,u],[p,A],[l,B],[p*l,C]])for(let w=1,n=c;n;w*=2){const k=Math.min(w,n),g=a*k;n-=k;for(let i=L+u;i>=g;i--)obs[i]|=obs[i-g];}
 let hit=0;
 for(let x=0;x<obs.length;x++){let ok=false;for(let j=0;j<=u;j++)for(let i=0;i<=A;i++){let z=x-j-p*i;if(z>=0&&z%l===0&&z/l<=D)ok=true;}
 if(obs[x]!==+ok)throw Error([s,p,l,u,x]);hit+=obs[x];cnt++;}
 if(u===0&&hit!==(A<l-1?(A+1)*(D+1):L+1-(p-1)*(l-1)))throw Error('count');
 }
}
return cnt;
})());
```
