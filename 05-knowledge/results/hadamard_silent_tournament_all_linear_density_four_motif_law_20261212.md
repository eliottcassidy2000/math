# All linear densities of silent tournament edits: four motifs and adjacent supports

The [first two linear carrier transitions](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) extend to a complete exponential-rate classification. At **any fixed linear density** alpha=k/n>0 with fixed parity b=k mod 2, only the two allowed support sizes nearest on either side of 2alpha need to be compared. Each support has one explicitly optimal carrier: copies of a transposition plus at most one motif of size 3, 4 or 5. This computes the rate without a growing search over permutation types.

The allowed supports are s≥3 for even k, and s=2 or s≥4 for odd k. For allowed s define M by the residue of s−2b modulo 4:
```
residue   0   1   2   3
M         0   5   4   3
```
The canonical profile L(s,b) is one cycle of length M if M>0, and (s−M)/2 transpositions. For alpha that equals s/2 for an allowed support, the rate is zero; the optimal carrier need not be unique at that scale. Otherwise use the two canonical profiles straddling 2alpha, or just the smallest allowed support if no lower neighbor exists. For each candidate take the rate I_L(alpha)=sup_(z>0) [alpha log z−log product P_a(z)] with P_a(z)=((1+z)/2)^a+((1−z)/2)^a. The smaller rate is exact. Between two consecutive means their rates cross exactly once. Away from means and crossings the winning canonical carrier is exponentially predominant conditionally on silence.

## Reduce arbitrary profiles to the four motifs

Fix the support size s and parity of the number of even cycles. For z≠1 put u=(1+z)/2 and r=(1−z)/(1+z). All profiles have the factor u^s; maximize product(1+r^a) over the moved cycle lengths.

1. **Long even cycles split.** Replace any even a≥6 by (2,2,a−4). The product grows strictly for 0<|r|<1 without changing the allowed parity. Two 4-cycles likewise improve to four 2-cycles.
2. **Long odd cycles split.** The same replacement works for odd a≥7. The positive-r case is immediate. For r=−w<0, with h=a−4≥3, the improvement after dividing by w² is 2+w²−w^(h−2)(1+2w²), at least (1−w)(2+w+2w²)>0.
3. **Two odd motifs combine.** Two odd lengths in {3,5} can become (2,a+b−2), with even-cycle count increased by two. At r<0 the old factors are <1 and the new ones >1. At r>0 the product grows because the sum of the two r-powers grows under the more unequal split, while their product stays fixed.
4. **Last odd motif.** If the remaining odd possibilities compete, they compare (3,2,2,2) with (5,4), or (5,2) with (3,4), cancelling the common twos. In the first comparison the (3,2,2,2) side wins: at r=−w the difference is w²(1−w)(3+2w+4w²+2w³+3w⁴), and positive r is immediate by comparing factors. In the second comparison (5,2) wins: for positive r by the more unequal split, and for negative r since 1−w⁵>1−w³ and 1+w²>1+w⁴.

These strict replacements leave exactly the profile in the table, so at any noncentral tilt no other partition of its support can tie it.

## Compare supports without enumerating them

For each parity the optimal product decreases strictly with s at 0<z<1, and increases strictly with s at z>1. The adjacent comparisons repeat after adding two transpositions. After cancelling common P_2 factors they are P_4 vs P_3 P_2, P_3 vs P_2², P_2² vs P_5, and P_5 vs P_4 P_2, with the initial odd gap P_2 vs P_4. In each listed inequality the left side is larger for z<1 and smaller for z>1; subtract the polynomials in x=z² and factor out (1−x). For example P_5−P_4 P_2=x(1−x)(3+x)/16.

The mean at support s is exactly s/2. Below the desired mean, the optimal tilt is z>1, so every farther-below support has strictly bigger rate than the nearest one (evaluate both at the nearest one's optimizing tilt). Above it use z<1 and the analogous comparison. In the gap, the lower profile has an increasing rate and the upper profile a decreasing rate. This gives the unique crossing and the full classification. The [linear phase proof](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) bounds all growing supports away from the conditional event and supplies the fixed-support lattice local limit. The same disjoint-support second moment shows silence with high probability whenever k=s n/2+O(sqrt(n)) with the right parity and a fixed allowed support s.

There is also an asymptotic period-four displacement. For consecutive supports s,s+1 at large s let V_s be the outside variance, equal to s/2 minus 0, 3/4, 1 or 5/4 for motif size 0,3,4,5 respectively. Then their crossing is
```
alpha_* = s/2 + 1/4 − (V_(s+1)−V_s)/(16V_s) + O(s^−2).
```
Indeed the fixed displacement rate is x²/(2V_s)+O(s^−3): the third cumulant is bounded (only one exceptional cycle), the fourth and higher analytic remainder at tilt O(1/s) costs O(s^−3), and the second-order dependence of the optimizing tilt does not increase that error. Equate the two Gaussian rates and expand their square-root variance ratio. The slope difference is order 1/s, giving the stated crossing error. The period-four dependence comes from which comparison parity changes the residual motif.

## Replay

Exhaustively compare 3,717 partitions at both signs of the tilt through s=28: 26,019 fixed-support and 350 adjacent-support checks.

```js
function replay(){
const zs=[.06,.17,.43,.89,1.13,1.8,3.17];
const P=(a,z)=>((1+z)/2)**a+((1-z)/2)**a;
const vals=(L,z)=>L.reduce((p,a)=>p*P(a,z),1);
function best(s,b){
 if(s<2||s===2&&!b||s===3&&b)return null;
 const r=(s-2*b+4)%4, m=[0,5,4,3][r]; 
 return (m?[m]:[]).concat(Array((s-m)/2).fill(2));
}
function* parts(n,a=2,tail=[]){if(n===0){yield tail;return;}
 for(let x=a;x<=n;x++)yield* parts(n-x,x,[...tail,x]);}
let profiles=0,comparisons=0,adjacent=0;
for(let b=0;b<=1;b++){
 let L=null;
 for(let s=2;s<=28;s++){
  const W=best(s,b);if(!W)continue;
  for(const T of parts(s))if((T.filter(a=>a%2===0).length&1)===b){
   profiles++;
   for(const z of zs){
    if(vals(W,z)<vals(T,z)*(1-1e-12))throw Error([s,b,z,W,T]);comparisons++;
   }
  }
  if(L)for(const z of zs){
   if(Math.sign(vals(L,z)-vals(W,z))!==Math.sign(1-z))throw Error([L,W,z]);adjacent++;
  }
  L=W;
 }
}
return {profiles,comparisons,adjacent};}
console.log(replay());
```
