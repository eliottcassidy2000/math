# Two physical dyadic grids: the twisted seam costs one extra speed

Let N=2^h, h≥2, and L=N/2. Use the strict badness threshold ||vt||<1/N for positive integer speeds v. Assume **no speed is divisible by 2N**. On the union of the odd grids over 2N and 4N, a bad-time cover needs at least **L+1** speeds of valuation zero or one. The threshold is sharp, with exactly **4L** minimum labelled edge patterns: 2L all odd, and 2L with one valuation-one speed. For N=16 this is nine low-valuation speeds and 32 patterns. Counts are of distinct physical marks in the indexed grids, not integer speed tuples or rotation classes.

## Keep the shared residue, not two free phases

Use [the fine-grid cycle and chord encoding](https://github.com/eliottcassidy2000/math/blob/d3878182d57351888f8742e0855b410196a0d490/research/lonely-runner-second-dyadic-grid-cycle-chord-matching.md). Modulo sign, index the fine numerators by 3^x for x mod 2L and the coarse numerators by 3^r for r mod L. An odd speed contributing fine edge x→x+1 has just one bad coarse vertex, x mod L: at denominator 2N only the residues ±1 are strictly bad for an odd speed, and reduction preserves its inverse. A valuation-one speed contributes the chord r↔r+L only on the fine grid. Every other permitted speed is safe on both. Thus a coarse cover needs an odd start over every r. Each edge and chord is realized by a positive speed: choose an inverse odd residue for an edge, or twice an inverse odd residue for a chord. Adding multiples of 4N supplies arbitrarily many distinct representatives without changing the marks.

First choose exactly one odd start r+L b_r per coarse vertex, for b_r in {0,1}. Over each r there is an outgoing edge from bit b_r, and one incoming from b_{r−1}, except that crossing from L−1 to 0 flips the incoming bit. A fine vertex is uncovered over r precisely when those two bits agree. Call this a defect; one chord over r fills it. An ordinary zero-defect step therefore swaps the bit, and closing the cycle requires *one additional twist*. With L even, zero-defect transport has no solution with this closure. This proves the lower bound with L marked speeds. If one extra speed is allowed:
- With L odd speeds and one chord there must be just one defect. Choose its site in L ways, and choose the starting bit in two ways; all other bits are forced.
- With L+1 odd speeds, there must be one coarse residue with both starts, unless a duplicate is wasted. The doubled start fills both fine vertices at its own residue and at the following residue. The remaining singleton bits lie on one path; no-defect transport on that path determines them up to one binary choice. This gives another 2L patterns. A wasted duplicate is impossible by the lower bound.

Without the hypothesis excluding multiples of 2N, one of those speeds may kill the coarse grid outright without touching the fine grid. The result does not handle that case or clear the unrestricted sixteen-runner problem.

## Integral tensor and recursion

Write J for the integral 2-by-2 swap matrix. Use the same tensor T(z)=zI+J at each coarse vertex, with a weight z for a defect. The seam is not the ordinary trace: the registered contraction gives

    D_L(z) = tr(J T(z)^L) = (z+1)^L - (z-1)^L.

For even L every possible defect count is odd, and exactly 2 binom(L,d) lifts have d defects. If optional (distinct) chords have weight w, each zero-defect site has weight 1+w and each defect site has weight w. The same contraction with T=wI+(1+w)J gives exactly

    Q_L(w) = (1+2w)^L - 1.

In particular, with one odd start over each residue, the number of two-grid covers using exactly k≥1 chords is 2^k binom(L,k). At L=2^m, its exact dyadic valuation is k+m−v₂(k): use k binom(L,k)=L binom(L−1,k−1) and the oddness of all row L−1 coefficients mod 2. For the same reason, every nonzero coefficient of D_L has valuation m+1. The unnormalized trace reduced mod 2 vanishes and cannot tell a zero-defect impossibility from a positive even count. There is an integral two-register verifier: start (a,b)=(1,0), update (a,b)→(za+b,a+zb) at each ordinary site, and read 2b at the seam. Its integer lattice is retained; the ± eigenvector change of basis has determinant 2 and is not reversible over the dyadic integers. This is a concrete finite arithmetic tensor test in the spirit of the [archived integral seam comparison](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md). It is not an application of the preprint's adelic height bounds.

[Kleene's second recursion theorem](https://www.cambridge.org/core/journals/journal-of-symbolic-logic/article/abs/on-notation-for-ordinal-numbers/8E7DD0884850CD48531D480762321541) concerns fixed points of program transformations modulo their computed behavior, not fixed boundary states of T. One precise way to use it here: take the computable program transformer which compiles an index e into a verifier returning (1,0) at height 0, and at height s>0 evaluating program e at height s−1 and applying the displayed update. The recursion theorem supplies a self-indexed verifier; induction on s, not the recursion theorem, proves its totality and correctness. Gluing after exactly L steps certifies the obstruction with a separate seam read. Replacing the decreasing call by a same-height call invalidates that proof, even though program fixed points are still available. This sharp separation parallels the archive's [finite transfer versus well-foundedness test](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/z2_ordinal_signed_interfaces_20261205/README.md).

## Physical residue replay

```js
const pop=n=>{let c=0;while(n){n&=n-1;c++;}return c;};
const mod=(a,m)=>((a%m)+m)%m;
function replay(N){
 const L=N/2,F=(1<<N)-1,C=(1<<L)-1, fs=[],cs=[];
 const reps=m=>{let a=1,A=[];for(let i=0;i<m/4;i++){A.push(a);a=(a*3)%m;}return A;};
 const fine=reps(4*N),coarse=reps(2*N);
 function bad(v,A,m){let r=0;A.forEach((a,i)=>{const y=mod(v*a,m);if(N*Math.min(y,m-y)<m)r|=1<<i;});return r;}
 for(let type=0;type<2;type++)for(let i=0;i<(type?L:N);i++){
   const w=Array.from({length:4*N},(_,j)=>j).find(j=>mod(j*fine[i],4*N)===1);
   const v=(type?2:1)*w;
   const f=bad(v,fine,4*N),c=bad(v,coarse,2*N);
   const expectedF=(1<<i)|(1<<((i+(type?L:1))%N)), expectedC=type?0:1<<(i%L);
   if(f!==expectedF||c!==expectedC)throw Error("physical grid");
   fs.push(f);cs.push(c);
 }
 let minima=[0,0,0], defects=Array(L+1).fill(0), joint=Array(L+1).fill(0);
 for(let i=0;i<=C;i++){
   let fm=0;
   for(let k=0;k<L;k++)fm|=fs[k+(((i>>k)&1)*L)];
   const d=pop(F^fm);defects[d]++;
   for(let j=0;j<=C;j++){
     let fm1=fm;
     for(let k=0;k<L;k++)if(j>>k&1)fm1|=fs[N+k];
     if(fm1===F)joint[pop(j)]++;
   }
 }
 function go(i,n,od,f,c){
    if(n>L+1||n+(N+L-i)<L)return;
    if(i===N+L){
      if(f===F&&c===C){
        if(n<L+1)throw Error("below threshold");
        minima[n-od]++;
      }
      return;
    }
    go(i+1,n,od,f,c);
    go(i+1,n+1,od+(i<N?1:0),f|fs[i],c|cs[i]);
 }
 go(0,0,0,0,0);
 const binom=(n,k)=>k===0?1:binom(n-1,k-1)*n/k;
 for(let i=0;i<=L;i++){
   if(defects[i]!==((i&1)?2*binom(L,i):0))throw Error("defects");
   if(joint[i]!==((i===0)?0:2**i*binom(L,i)))throw Error("tensor");
 }
 if(minima[0]!==2*L||minima[1]!==2*L||minima[2])throw Error("minimum");
 return {N,defects,joint,minima};
}
for(const N of [4,8,16])console.log(replay(N));
```
