# First cross rung: exact minimum-cross bank and sharp shores through twelve

At cut demand 2s−1 on two even shores of size s≥4, quantify over cuts meeting each shore oddly. This is a finite pair-XOR read model, with total parity trusted, not an actual-prime result.

**Results.**
1. With exactly the minimum possible s cross reads, the best bank has s²−F(s) total reads, where
   ```
   F(s) = max_{1≤r<s} min { binom(r,2), s/2−r }.
   ```
   A partial deletion graph amongst the centers improves the [distributed-star construction](https://github.com/eliottcassidy2000/math/blob/3a95fa6fc7ee2b9811b44e56bd8293c73d878a89/research/gilbreath-pair-xor-first-cross-rung-distributed-stars.md) when a full extra center clique is unaffordable.
2. Without restricting the number of crosses, every bank for s≥8 needs at least s²−s/2+3 reads. Consequently the **global** minima for s=4,6,8,10,12 are **16,35,63,98,141**. No global formula for all larger s is claimed.

## Exactly s crosses

If both shores contain a cross-isolated vertex, their mixed two-site cut fails. Thus one entire shore B is covered. With s crosses, every vertex of B is a leaf; A must have an isolated vertex, since the alternative perfect cross matching fails at any matched pair. The cut combining an isolated A vertex with a B leaf forces both internal degrees s−1. Consequently all deletions lie amongst the r centers in A. If r=1 there is nothing to delete. For r≥2, let c_i be the size of center i's star, and d_i the center's internal omitted degree. Taking the A singleton with an assigned B leaf gives c_i≥d_i+2. Taking the A singleton with the complement of a nonassigned B leaf gives c_i≤s−d_i−2. The omission budget e consequently obeys e≤binom(r,2) and 2e+2r≤s.

For attainment, if r_0 is largest with r_0(r_0+1)≤s, only r_0 and r_0+1 need be considered for the maximum (the two sequences in the minimum are monotone in opposite directions). Use the full star at s=4. Otherwise choose a maximizing r with either r=2,s≥6 or r≥3,s≥r(r−1)+4; if choosing r_0+1 does not give a strict improvement, take r_0. Delete any e=F(s) edges amongst the r centers. Each c_i can start at d_i+2 since s≥2r+2; the intervals [d_i+2,s−d_i−2] have total lower sum at most s and total upper sum at least s, so allocate the s leaves within them.

The singleton and complementary-singleton cuts now pass. For larger cuts let u,v be the smaller split sizes on each shore. If u≥3, A contributes at least u(s−r−u+1), which is at least s by checking the ends of [3,s/2]; B contributes at least s−1. If u=1,v≥3, combine s−r from A and 3(s−3) from B. These inequalities hold for the stated range of s and r. This proves the exact restricted bound, even against cross banks not initially assumed to be stars.

## A new unrestricted lower bound

The [low-band argument](https://github.com/eliottcassidy2000/math/blob/1ef7e14769d04dc2e81ca3121b6b1abf741d2e53/research/gilbreath-balanced-pair-xor-complete-low-band-and-cross-edge-jump.md) excludes fewer than E_0+2 reads, where E_0=s²−s/2. Suppose E=E_0+2 and s≥8. Write c_a,d_b for cross degrees and t_a,u_b for omitted internal degrees. Put δ_a=c_a−t_a, ε_b=d_b−u_b. If x_ab is the cross adjacency, the mixed two-site cut requires
```
δ_a+ε_b ≥ 1+2x_ab,   Σδ_a+Σε_b=s+4.
```
Also the total crosses X=s+Z obeys 0≤Z≤s, by the mixed-cut average.

**If one shore has an isolated vertex**, take it in A. The inequalities force ε_b≥1 everywhere; write w_b=ε_b−1 and W=Σw_b=Z−2D_B≤s, where D_B counts omissions in B. Then Σδ_a=4−W. If some w_b=0, all δ_a≥0 and any edge incident with a zero-w vertex needs δ_a≥2; so W≤2. If W=0, all cross centers have δ≥2 and there are at most two, with no omissions incident to noncenters (δ=−t there). Hence D_A≤1 and E=s²+(Z+W)/2−D_A≥s²−1, a contradiction. If W=1, there is just one center with δ≥2, and at most one other active row, of δ=1 whose only possible neighbor is the unique w=1 column. That row has t=0, so there is no A omission. If W=2 and the positive w values are 1,1, only the unique δ=2 center can have a cross, so again there is no A omission. If W=2 is concentrated at one column, the other s−1 columns each have degree one, joining the unique δ=2 center, and have u=0. This forces u=0 also at the exceptional column (omissions have two endpoints). The exceptional column has degree three. At most four A vertices are active, yet the center's omitted degree is ≥s−3, impossible for s≥8. Finally, if all w≥1 then W=Z=s, all w=1 and D_B=0. Every B vertex has cross degree two. Active A vertices have δ≥1 and inactive ones δ≥−1. The sum 4−s forces exactly two centers with δ=1. Both touch all B vertices and therefore omit every within-A edge, inducing omitted degree at least two on each noncenter despite its required degree one.

**If neither shore has an isolated vertex**, the minima of δ and ε sum to one: the inequality gives at least one, and a sum of at least two would force total ≥2s>s+4. Subtract the respective minima on the shores. The resulting nonnegative vertex labels sum to four, and a cross needs endpoint labels summing to at least two. Each shore has a zero label, and that vertex must meet a label at least two on the other shore. Thus each shore has exactly one label-two vertex, all others zero. The low vertices must attach to the high vertex on the opposite side, so each has cross degree one. The original minima are therefore 0 and 1 in some order (otherwise a low vertex would have negative omitted degree). On the shore with minimum one the low vertices omit nothing, yet its high vertex has cross degree at least s−1 and shifted original value three, giving omitted degree at least s−4>0. Contradiction.

This rules out E_0+2. Combine the resulting unrestricted lower bound with the minimum-cross construction at s=8,10,12, and the earlier E_0+2 bound at s=4,6. The distinction between a named pair bank and a residue histogram follows the [pair-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9c81a8fd5200444d3917e92aea05753be0f484f3/abstract-concepts/gilbreath-moment-adaptive-fault-and-pair-read-budgets.md). The [high-noise optimizer classification](https://github.com/eliottcassidy2000/math/blob/880d6bc922e28d2d7f723ad95d82487a63385762/research/gilbreath-pair-xor-balanced-high-noise-all-optimal-banks.md) similarly extracts structure from mixed-pair equalities, but in a different range. Here the unit of progress is a read-bank bound, not a bound for actual-prime iterated differences.

## Replay of the small attaining banks

```js
const F=s=>Math.max(...Array.from({length:s-1},(_,i)=>i+1).map(r=>Math.min(r*(r-1)/2,s/2-r)));
function make(s){
 const r=Array.from({length:s-1},(_,i)=>i+1).find(r=>Math.min(r*(r-1)/2,s/2-r)===F(s)),e=F(s);
 if(r===1)return {r,e,holes:[],c:[s]};
 const holes=[];for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)if(holes.length<e)holes.push([i,j]);
 const d=Array.from({length:r},(_,i)=>holes.filter(([u,v])=>u===i||v===i).length),c=d.map(v=>v+2);
 for(let rem=s-c.reduce((a,b)=>a+b,0),i=0;rem&&i<r;i++){
 const x=Math.min(rem,s-d[i]-2-c[i]);if(x<0)throw Error("cap");c[i]+=x;rem-=x;
 }
 if(c.reduce((a,b)=>a+b)!==s)throw Error("star sizes");return {r,e,holes,c};
}
function verify(s){
 const {r,e,holes,c}=make(s),full=(1<<s)-1,star=[];
 for(let a=0;a<r;a++)for(let j=0;j<c[a];j++)star.push(a);
 const pop=n=>{let x=0;for(;n;n&=n-1)x++;return x;};
 const Q=Array.from({length:full},(_,i)=>i+1).filter(i=>pop(i)%2);
 let cut=Infinity;for(const A of Q)for(const B of Q){
 const u=pop(A),v=pop(B);let z=u*(s-u)+v*(s-v);
 for(const [i,j] of holes)z-=((A>>i)^(A>>j))&1;
 for(let j=0;j<s;j++)z+=((A>>star[j])^(B>>j))&1;
 cut=Math.min(cut,z);
 }
 if(cut!==2*s-1)throw Error(s+" "+cut);return [s,r,s*s-e,cut];
}
const got=[4,6,8,10,12].map(verify);
if(String(got.map(x=>x[2]))!=="16,35,63,98,141")throw Error("unexpected replay");
```
