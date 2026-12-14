# The two-binomial motif has an exact one-seam price

For the binary motif B_d(z)=(1+z)(1+z^d), with integer d>=2, let rho_d(m) be the least mean of a periodic nonnegative integer cover x for which each translated copy of the motif has at least m marks. Then
```
rho_d(m) = m/4                                   if d or m is even;
rho_d(m) = m/4 + 1/[4(d(m+1)+1)]                  if both are odd.
```
The case d=3 is the repeated-root example in [Hadamard's 1/m theorem](https://github.com/eliottcassidy2000/math/commit/7cd2242d56c3555f1823c444b0b7c8b1a7c56ce2); the [general drift-depth result](https://github.com/eliottcassidy2000/math/commit/47861716bd8ec1241cf6908d3905bfeb526c7ead) provides the order. Here the exact answer comes from controlling two neighboring phases of the drift and constructing a single slack unit at the seam. This is an integer stencil-cover result, not a claim about prime gaps.

## Upper bound

The even-m case uses x alternating m/2 and zero when d is odd. When d is even, put A=2^v_2(d). On residues modulo 2A, put m marks at even positions in [0,A), zero elsewhere. Of the two consecutive pairs starting at i and i+d, the even member in the second pair is the translate of the even member in the first pair by d; this swaps the two halves modulo 2A. Exactly one of the four marks equals m. Both cases reach the counting lower bound.

Let m=2k+1 and d be odd. Build k+1 blocks of length 2d, followed by one extra zero, for period N=2d(k+1)+1. In block j=0,...,k use j at every odd site; use k+1−j at even sites in its first half, and k−j at even sites in its second half. All the marks are nonnegative.

For a direct check, formally continue the block rule beyond j=k without reduction. The extra zero is exactly the first entry of its next block. Put u_i=x_i+x_(i+1) on that unwrapped sequence. Because d is odd, u is k+1 on the first d sites of every block and k on the last d, including the transition to the next block. Therefore u_i+u_(i+d)=m throughout. Immediately after the selected period, the next d formal entries agree with the first d entries of the chosen period: alternating k+1,0. The following formal entry is −1 at within-block index d+1, whereas the wrapped entry at index d is 0. Only the last row of the period uses that one changed entry, at offset d+1. So the periodic word has total slack **exactly one**, with all its other rows tight. Since each mark is counted four times, this produces the claimed density.

## Lower bound: two adjacent phases share their budget

Again write u_i=x_i+x_(i+1). In a run of length ell with zero cover slack, from i=0 through ell−1, the rule is u_(i+d)=m−u_i. Iterating x_(j+1)=u_j−x_j gives
```
D_i = x_(i+2d)−x_i = sum_(j=0)^(2d−1) (−1)^(j+1) u_(i+j)
```
for i=0,...,ell−d. Pairing the two halves shows D_i is odd, since d and m are odd. Also D_(i+1)=−D_i throughout this range (their sum is u_(i+2d)−u_i=0). Thus over every available stretch in one residue mod 2d, a step drifts by the same signed nonzero integer, with opposite directions in adjacent phases.

Suppose ell>=2d(k+1)+1. For each i in {0,1,d,d+1}, the k+1 steps starting at i,i+2d,...,i+2dk are available: the last start is <=ell−d. In one of each adjacent pair (0,1) and (d,d+1), the drift is decreasing. Its initial mark must be at least k+1 to stay nonnegative. Hence u_0>=k+1 and u_d>=k+1, contradicting u_0+u_d=m=2k+1.

Every positive-slack site in a cyclic cover of odd parameters can therefore be followed by at most 2d(k+1) zero-slack sites before the next positive one. A completely tight cycle is impossible by the same argument on its periodic extension. Each positive slack is an integer of at least one, so mean slack is at least 1/N. Dividing by four gives equality with the construction. Moreover at equality the slack is one at exactly every N-th site and zero elsewhere. The first-order constant for every fixed odd d is therefore 1/(4d) in m(rho_d(m)−m/4), sharpening the order statement.

## Rigidity at odd parameters

Every optimal periodic cover in the odd case is a translate and repetition of the exhibited one-seam word. Indeed the slack pattern is forced, so after shifting it into phase, subtract the exhibited periodic word from any other optimal word to obtain a periodic sequence y with (1+S)(1+S^d)y=0, where S is the shift. Set v=(1+S^d)y. The first factor makes v alternating. On an even common period its alternating sum is also zero because d is odd and v=y+S^d y. Hence v=0, and y_(i+d)=−y_i; in particular y has period 2d. The exhibited word contains a zero and has period N≡1 mod 2d. Repeating that zero through all N-translates samples all 2d phases of y, and nonnegativity of the competing cover says y>=0 on every phase. Its antisymmetry forces y=0. This uses periodicity of the competitor; no claim about all nonperiodic schedules of the same asymptotic density is needed.

## Replay

The proof covers every d and m; this checks the explicit periodic words on a finite grid of parameters, including every kind of parity and seam.

```js
let cases=0,rows=0;
for(let d=2;d<=91;d++)for(let m=1;m<=90;m++){
 let x;
 if(d%2&&m%2){
  const k=(m-1)/2,N=d*(m+1)+1;
  x=Array.from({length:N},(_,i)=>{if(i===N-1)return 0;const j=Math.floor(i/(2*d)),l=i%(2*d);return l%2?j:k-j+Number(l<d);});
 }else if(d%2){
  x=[m/2,0];
 }else{
  const a=d&-d,N=2*a;
  x=Array.from({length:N},(_,i)=>i%2===0&&i<a?m:0);
 }
 const N=x.length;
 let sum=0,bad=0;
 for(let i=0;i<N;i++){
   const s=x[i]+x[(i+1)%N]+x[(i+d)%N]+x[(i+d+1)%N]-m;
   if(s<0||x[i]<0)throw Error([d,m,i,s]);sum+=s;bad+=+(s!==0);rows++;
 }
 if(sum!==+(d%2&&m%2)||bad!==sum)throw Error([d,m,sum,bad]);
 cases++;
}
console.log({cases,rows});
```
