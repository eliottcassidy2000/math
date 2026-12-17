# Balance centered frieze rounding; a literal ternary chart of height 130

The [centered thirteen-clock lift](https://github.com/eliottcassidy2000/math/blob/b6f074c91cc095fabdb33a77f32b5f443141c550/research/cyclic-thirteen-fixed-integer-sign-and-ternary-score-lift.md) rounds the first n−1 columns then puts accumulated error into the last one. The [recent coefficient-field comparison](https://github.com/eliottcassidy2000/math/blob/fccf466da425ec81df0db7ca841bffa0373f2158/research/cyclic-thirteen-frieze-exact-number-field-rank-spectrum.md) gives a centered literal-sign integer table with maximum bracket 136. Balancing the rounding gives a sharp entrywise error bound and an explicit table of height **130**. This is an upper bound, not an optimality claim.

## Sharp centered rounding

Let x_1,…,x_n be real numbers summing to zero and r_i integer residues modulo M with Σr_i≡0 mod M. There exist z_i≡r_i mod M summing to zero with max_i |z_i−x_i|≤M(1−1/n). Put y_i=(x_i−r_i)/M; their sum is an integer. Round all down, then round up exactly the h largest fractional parts, where h is the integer sum of fractional parts. For h>0, order the fractions as f₁≥…≥f_n. Since the first h−1 terms sum to at most h−1, f_h≥1/(n−h+1). Since the first h+1 terms are at least f_(h+1), f_(h+1)≤h/(h+1). Thus neither the largest upward nor downward error exceeds 1−1/n in scaled units. If h=0 there is no error. Sharpness: when every fractional part is 1/n, an upward round is necessary and costs 1−1/n. This distributes the exact sum constraint rather than loading it onto one vertex.

For a real centered standard symplectic frame with 2r rows, column norms ≤B, smallest bracket magnitude η>0, and largest H, set E=M sqrt(2r)(1−1/n). First scale the real frame by N. Round each row to the prescribed centered residue row. Each column error is ≤E, so the bracket error relative to the scaled real table is at most 2NBE+E². Thus N²η>2NBE+E² ensures every strict arrow sign, and the maximum integer bracket is ≤N²H+2NBE+E². Modular brackets are retained by the frame residues and zero runner scores by the exact centering. CRT combines prescribed local centered frames over coprime moduli before rounding, when the same number of plane rows suffices at each prime. This does not overcome the known rank-ten obstruction at 13 for a six-row frame.

## Exact 130 certificate

The comparison is C=UᵀPU. The construction used the real rank-six circulant with weight (3+sqrt(13))/2 on quadratic-residue steps and 1 on the other steps, re-expressed at anchors 0,1,3,6,10,11. Unequal anchor scales 5,5,5,4,4,5 precede balanced rounding. The following checks the result independently of how it was found:
```js
const upper=[4,4,-2,-5,1,-1,-2,5,-4,5,2,1,-7,-2,5];
const U=[[5,0,-12,0,-10,17,0,7,-5,-12,0,0,10],[0,5,-34,0,-17,39,0,17,-22,-22,0,0,34],[0,0,17,5,5,-22,0,-12,17,12,0,0,-22],[0,0,8,0,5,-13,4,-8,9,4,0,0,-9],[0,0,-21,0,-9,26,0,8,-13,-17,4,0,22],[0,0,-29,0,-10,34,0,12,-22,-17,0,5,27]];
const P=Array.from({length:6},()=>Array(6).fill(0));
let t=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){P[i][j]=upper[t++];P[j][i]=-P[i][j];}
const C=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>
 U.reduce((z,v,k)=>z+v[i]*P[k].reduce((s,x,l)=>s+x*U[l][j],0),0)));
const F=new Set([1,3,7,8,9,11]),mod=x=>(x%3+3)%3;
let H=0,m=Infinity;
for(let i=0;i<13;i++){
 if(C[i].reduce((s,x)=>s+x,0))throw Error("score");
 for(let j=0;j<13;j++){
  const v=i===j?0:F.has((j-i+13)%13)?1:-1;
  if(Math.sign(C[i][j])!==v||mod(C[i][j]-v))throw Error("sign or first digit");
  if(i!==j){H=Math.max(H,Math.abs(C[i][j]));m=Math.min(m,Math.abs(C[i][j]));}
 }
}
const pf=L=>L.length?L.slice(1).reduce((s,j,k)=>s+(-1)**k*C[L[0]][j]*pf(L.filter(x=>x!==L[0]&&x!==j)),0):1;
if(H!==130||m!==1||!mod(pf([0,1,3,6,10,11])))throw Error("height or rank");
```
The least nonzero magnitude is 1, so the smaller maximum is not an improvement in minimum margin. The exact signs, first ternary digits, and scores are unchanged; weighted translations are not. The result is not a physical Mondrian port construction.
