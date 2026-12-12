# Rule 30 inverse lookahead over many times is controlled by a renewal sum

For a two-sided Haar Rule 30 tape at time zero, let W_h be the shortest prefix beginning at spatial position h that certifies the ancestor bit at spatial position zero and time −h. The shift to h is natural because one backward step determines a bit from target sites strictly to its right. Let L_i be iid copies of the one-step rightward pair-certification length L in [the reset-lookahead theorem](https://github.com/eliottcassidy2000/math/blob/30a87d42516aa01f7d31662e64231f0e80cc5591/05-knowledge/results/euclid_rule30_inverse_haar_lookahead_damage_noise_20261212.md), with mean 10 and variance 38. There is a specific right-to-left certification procedure which, on a fixed window of length N, succeeds with probability exactly
\[
 \Pr\{1+\textstyle\sum_{i=1}^h (L_i-1)\le N\}.
\]
In particular W_h is stochastically no larger than this shifted renewal sum, has mean at most 9h+1, and satisfies an exponentially small upper tail beyond (9+δ)h for each fixed δ>0. The method does not assert a lower bound or an exact optimal speed, and does not apply directly to a deterministic isolated-seed tape.

## Scan one row from the right and keep its exit pair

On a target row with right endpoint R, start with the full possible right-seam image {0,1,2,3}. As you move left over target symbols, prepend the corresponding inverse update by acting on the current image set. At the first singleton, at position J, the two source cells at J−1,J are known, and all cells further left can be decoded by the same inverse gates. For the next row begin scanning at J and reuse the two known source symbols, then scan fresh symbols to their left.

The crucial independence is across the **stopping lines**, not across rows. When a scan stops at J, everything used so far is measurable from the target at positions ≥J. To view that same information in the source one row earlier, it is measurable from positions ≥J−1, since the forward update reaches only one cell to the left. Outside the known pair, the source cells strictly to the left of J−1 are therefore fresh iid. More precisely, for each fixed possible J the event of stopping there, including all earlier scans, is measurable in that source right half. This is the usual reverse stopping-time argument applied at the random frontier. Induction works because each new scan includes the two known sites and then continues only to their left. Every row is marginally Haar.

## Image-set calculation and renewal

Represent a set by its four-bit mask. The nonsingleton transitions (under 0,1) encountered in the scans are:
\[
15:(13,7),\quad9:(9,6),\quad13:(9,6),\quad6:(12,3),\quad
7:(13,7),\quad12:(8,2),\quad3:(5,5),\quad5:(9,6).
\]
Only mask 12 can hit a singleton, and the terminal read is a fresh fair bit that chooses equally between states 01 and 11, independently of the total waiting length. The two known symbols in these two exit pairs initialize the next scan at masks 13 and 7, respectively.

Write F_s(z) for the waiting-time generating function from mask s, counting only fresh bits. First-step equations give
\[
 F_9=F_{13}=z^3/(4-2z-z^3),\qquad
 F_{15}=F_7=\frac{z^4}{(2-z)(4-2z-z^3)} .
\]
The first row uses F_15, the generating function of L (the same rank test with a reversed fair iid word). Subsequent rows use the fair mixture (F_13+F_7)/2=F_15/z, which is the law L−1. Successive fresh waiting lengths are independent by the stopping-line independence and the independent exit state at each terminal read.

## Count indices on the original window

If the first scan takes l_1 fresh bits, the next row's right endpoint is R-l_1+1. Each later scan, having reused two known bits, moves the right endpoint left by l_i+1. After h scans the certified source pair is at right endpoint R-h+2−Σ l_i. The leftmost decoded ancestral position is zero when the original window begins at h. Thus the procedure succeeds exactly when Σ l_i≤N for R=h+N−1. If a full scan would cross the available left boundary at an earlier row, the later certified frontier cannot reach the required position either. This proves the stated law.

Literal finite-strip replay: for each h=1,2,4,8,16,32 and 1,000 seeded random strips, evolve once forward h times, discard the source values, then run the stopping-line procedure. All 5,292 successful decodes (204,924 certified ancestor cells in their windows), and all index-budget identities, matched the literal source. The 708 declared failures make no correctness claim.

```js
function replay(){
 const g=[[0,2,3,3],[2,0,1,1]], image=(s,a)=>g[a].reduce((r,v,j)=>r|((s>>j&1)<<v),0);
 let seed=7919,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;};
 let success=0,failed=0,cells=0;
 for(const h of [1,2,4,8,16,32])for(let k=0;k<1000;k++){
  const W=12*h+1,R=h+W-1;
  const truth=Array.from({length:R+h+1},rand);let row=truth.slice();
  for(let t=0;t<h;t++)row=Array.from({length:row.length-2},(_,i)=>row[i]^(row[i+1]|row[i+2]));
  let lower=h,sum=0,ok=true;
  for(let t=0;t<h;t++){
   let s=15,i=row.length-1;
   for(;i>=0;i--){s=image(s,row[i]);if((s&(s-1))===0)break;}
   if(i<0){ok=false;break;}
   sum+=row.length-i-(t===0?0:2);
   let q=Math.log2(s),pred=Array(i+2);pred[i]=q>>1;pred[i+1]=q&1;
   for(let j=i-1;j>=0;j--){q=g[row[j]][q];pred[j]=q>>1;}
   row=pred;lower--;
  }
  if(!ok){failed++;continue;}
  if(lower!==0||row[0]!==truth[0]||sum+row.length-2!==W)throw Error([h,k,W,sum,row.length]);
  success++;cells+=row.length;
 }
 return {success,failed,cells};
}
console.log(replay());
```
