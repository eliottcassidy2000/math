# The 34-wing apex reader: complete bias classification at 36 masks

**PROVED.** [Hadamard's exact reader bound](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad) gives 36 masks for the 34-wing and 56 masks for the 55-wing. A universal reader must reproduce the fair one-apex Hamilton mean for every named tournament on its wing. The necessary and sufficient conditions are zero inner products between distinct contact columns and one common signed column sum. The masks do not need to have fair marginals: the total of the linear apex charges is zero. [Euler classified the minimal reader's bias on the 55-wing](https://github.com/eliottcassidy2000/math/commit/bb9fbd214193c4d4aa8083a5b914051d8df045b5) via the single missing Hadamard column. This extends the result to **two missing columns**, where there are two qualitatively different ways to be biased.

## Two missing columns always complete

Let X be a 36-by-34 sign matrix with XᵀX=36I. The matrix 36I−XXᵀ is positive semidefinite of rank two, with both nonzero eigenvalues 36. It has diagonal 2 and all off-diagonal entries even. Represent it as the Gram matrix of 36 vectors in a real plane. Each vector has squared norm 2, so by Cauchy–Schwarz any two vectors are either equal, opposite, or orthogonal. The vectors occupy exactly two perpendicular axes. Rotate the axes by 45 degrees; every row vector then has coordinates both ±1. Its two coordinate columns p and q satisfy ppᵀ+qqᵀ=36I−XXᵀ, and the two nonzero eigenvalues ensure pᵀq=0 and both squared norms are 36. Thus [X p q] is Hadamard. Any sign completion differs only by signs and order of the last two columns, since each of the two axes must go to a diagonal of the sign square. This completion argument applies to any even order with precisely two missing columns.

## The possible biases and their exact row profiles

Write s for the common sum of the 34 contact columns; reverse all contact signs if needed to have s≥0. Independently sign and order p,q so their sums t,u have t≥u≥0. Parseval for the constant vector over the completed columns gives

    34s²+t²+u² = 36².

Since p,q disagree in exactly 18 rows, their sum is at most 2 in each of the other 18 rows and zero on disagreements. Thus t+u≤36. The three sums are even. Checking those integer conditions leaves only

    (s,t,u) = (0,36,0), (2,34,2), (6,6,6).

Both nonzero cases are attained. In terms of the probability that the apex points to a specified contact, the five possible marginals are **1/2, 1/2±1/36, 1/2±1/12**. There are no intermediate biases at this minimum bank size.

The row profiles in the positive cases are forced, not just achievable. Expand the constant vector in the columns of the completed Hadamard matrix:

    s·row_sum_X(i) + t p_i + u q_i = 36.

The counts for the four pairs (p_i,q_i)=(ε,η) are (36+εt+ηu)/4 by orthogonality. This gives:

| Common contact column sum | Number of masks by apex outdegree |
|---:|---|
| 2 | 18 masks of degree 17; 17 of degree 18; 1 of degree 34 |
| 6 | 12 masks of degree 19; 18 of degree 20; 6 of degree 21 |

The negative cases complement the profile. The first branch is exactly the single-row mutation: reversing the unique all-plus contact row recovers a balanced bank, and starting from any balanced bank, flipping a row and choosing the contact signs gives this branch. The second is exactly deletion of two columns of a *regular* Hadamard matrix after signs: all 36 completed column sums are 6, and orthogonality then forces all row sums to be 6 as well. At maximum common bias there is no extreme mask at all. This is the structural difference from the 55-wing, whose unique nonzero absolute bias of signed means is 1/28 and comes only with an all-plus mask.

For a concrete maximum-bias bank, the replay exhibits a Menon difference set with parameters (36,15,6) in Z₆×Z₆. Make a signed table with a minus on its differences and a plus elsewhere. The uniform row and column sums are 6 and the pair overlaps give exact orthogonality. This is the group-table construction for regular Hadamard matrices described in [Circulant Hadamard matrices, old and new, Proposition 7.9](https://hexagonmath.org/pdf/2612.00493v1#page=32); the listed set is checked directly. Delete two columns, or normalize one column and delete that and one other to get the balanced branch. The signed table preserves a prescribed quadratic reader, not the output distribution of a fair seam, and it gives neither the Chan–Pak conjecture nor an absolute shtuka.

## Addendum: one Hamilton mean versus the full recursive signature

Write P_k(T) for the number of ordered covers of all old vertices by k nonempty directed paths, with P_0=1 only for the empty tournament and out-of-range entries zero. A simultaneous shift in all contact marginals does not affect the mean of **any** P_k. Exactly, if the signed first moments are a common μ and all mixed second moments vanish, adding one apex gives

    E P_k(new) = k P_(k−1)(old) + k P_k(old) + (k/4) P_(k+1)(old).

This follows by deleting the apex in the cover. When it was isolated, restore it in one of k slots. When at a path end, either end of each path can receive it, and the two end probabilities sum to one by common marginals. When internal, deletion creates two consecutive ordered paths; there are k slots to join and the appropriate pair has probability 1/4. Thus both of the biased 36-mask banks reproduce the full recursive mean interface, not just one Hamilton mean. Independent stage banks preserve that result under repeated additions by conditioning at each step. These assertions are about expectations, not individual named attachments.

For a **single transitive wing**, fair mean of just P_1 may admit a much smaller bank. To see what the other counts demand, assume the bank is closed under complement (so first moments are zero), and let L_d=Σ_i E[s_i s_(i+d)] along the spine. Then reproducing **all** the fair P_k means is equivalent to the following exact half-size list:

    Σ_(d=1)^(n−1) binom(d−1,2j) L_d = 0    (0≤j≤floor((n−2)/2)).

To derive it, fix two endpoint positions i<j at separation d for the two old paths that would be joined through the apex. If exactly q other path labels are available, the outside-gap vertices have q+1 assignments each. The d−1 inside-gap vertices have q assignments in the order where the first marked path ends at i and the second begins at j, or q+2 in the reverse endpoint order. Within each class the order of the path is forced by transitivity. Inclusion–exclusion to make the k−1 other paths nonempty, and the k choices of adjacent marked path slots, express the correction as a nonzero constant times

    Σ_(q=0)^(k−1) (−1)^(k−1−q) binom(k−1,q) F(q+1),

where F(z)=Σ_d L_d z^(n−d−1)((z−1)^(d−1)+(z+1)^(d−1)). Triangular inversion over k=1,…,n−1 says F vanishes at z=1,…,n−1. It has degree at most n−2, so F is zero. Expanding around z gives exactly the even binomial moments above.

The very first condition j=0 already separates this signature from [Hardy's four-mask transitive-wing Hamilton reader](hardy_four_masks_fixed_transitive_apex_and_universal_mod4_obstruction_20261212.md). For a complement-paired bank of four rows, the two row sums s,t must satisfy s²+t²=2n, because Σ_d L_d=(E[(Σ_i s_i)²]−n)/2. At **n=55** this is impossible: s²+t²=110 would force 11 to divide both s and t (−1 is not a square mod 11), contradicting 11²∤110. So **no complement-paired four-mask bank on the 55-spine** can give the full recursive mean, despite one giving the Hamilton mean. At n=34 the first condition instead allows exactly absolute row sums {2,8}; the higher distance tests still apply. This is a constraint on a specified mark class, not a lower bound for four arbitrary masks without complement pairing.

## Exact replay

```js
const R=n=>Array.from({length:n},(_,i)=>i), ck=(x,m)=>{if(!x)throw Error(m);};
const M=x=>(x%6+6)%6;
const sub=(a,b)=>M(a%6-b%6)+6*M(Math.floor(a/6)-Math.floor(b/6));
const D=new Set([3,4,5,6,8,9,10,13,14,17,21,24,25,27,33]),V=R(36);
for(const t of V.slice(1))
 ck([...D].filter(x=>D.has(sub(x,t))).length===6,"Menon differences");
const H=V.map(g=>V.map(h=>D.has(sub(h,g))?-1:1));
const dot=(a,b)=>a.reduce((z,v,i)=>z+v*b[i],0),sum=a=>a.reduce((x,y)=>x+y,0);
ck(H.every((a,i)=>sum(a)===6&&H.every((b,j)=>dot(a,b)===(i===j?36:0))),"regular Hadamard");
const balanced=H.map(row=>row.slice(2).map(v=>v*row[0]));
const plus2=balanced.map((row,i)=>row.map((v,j)=>v*(i===0?-1:1)*-balanced[0][j]));
const plus6=H.map(row=>row.slice(2));
function audit(A,s){
 const C=R(34).map(j=>A.map(row=>row[j]));
 ck(C.every((a,i)=>sum(a)===s&&C.every((b,j)=>dot(a,b)===(i===j?36:0))),"reader moments");
 const bins={};for(const row of A){const w=(34+sum(row))/2;bins[w]=(bins[w]||0)+1;}return bins;
}
const b2=audit(plus2,2),b6=audit(plus6,6);audit(balanced,0);
ck(JSON.stringify(b2)==='{"17":18,"18":17,"34":1}'&&JSON.stringify(b6)==='{"19":12,"20":18,"21":6}',"row profiles");
const cases=[];
for(let s=0;34*s*s<=36*36;s+=2)for(let t=0;t<=36;t+=2)for(let u=0;u<=t;u+=2)
 if(34*s*s+t*t+u*u===36*36&&t+u<=36)cases.push([s,t,u]);
ck(JSON.stringify(cases)==="[[0,36,0],[2,34,2],[6,6,6]]","bias possibilities");
console.log({cases,b2,b6});
```
