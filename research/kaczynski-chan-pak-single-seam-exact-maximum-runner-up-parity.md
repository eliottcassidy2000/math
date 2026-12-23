# Chan–Pak marked single-seam maximum and exact runner-up at every pair of widths

2026-12-23. Transfers the all-radix positive seam comparison idea (39c96e14f5d71d0d2ea0fc9cbd03ac99f3faa9ee) to the strong one-apex seam family of e743b5bc45e37173c8b607d2ec9d1616456717d9 and the exact two-coordinate register bdfc6e8cd1af31d4cc6f3afe2e45d1f8912e8d14. This gives exact top and second distinct Hamilton-path counts for **all fixed shore widths** in that family, not all tournaments and not the unrestricted Chan–Pak conjecture.

For a strong binary shore word b of width m>=3, first bit1,last0, let B be its integer value, w_d=2^max(0,d−2), Q=sum of w_d over 1-before-0 inversions, h=1+2Q, l=1+B. The marked seam formula is H(A,C)=h_A h_C+l_A l_C−1.

## Universal comparison cone

The sum of the weights of all subsequent positions after a one at bit position j>=1 is 2^(j−1). Thus Q<=B/2, with equality precisely for a single one (no pair of ones removes a term). Also the final zero alone contributes at least B/4, so 1<=l/h<2. At fixed width m the sharp upper ratio is unique, word 1^(m−1)0, with
  R_m=(2^m−1)/(2^(m−1)+1).
Indeed its Q=B/4+1/2. If any other zero is present, the first one supplies at least one additional inversion beyond the final-zero baseline, giving Q>=B/4+1. Hence l/h<=2(B+1)/(B+6)<R_m (B<=2^m−2). The lower ratio 1 is attained by 10^(m−1).

It follows for arbitrary marked shore vectors (h,l) that a replacement difference (dh,dl) improves against EVERY partner of width m iff
  dh+dl>=0 and dh+R_m dl>=0.
For arbitrary widths the second cut is the limit dh+2dl>=0. This is an exact two-ray positivity cone, not merely a sufficient entrywise dominance rule. Any feasible convex dominance mixture among finitely many candidate shores has an optimal witness supported on at most two candidates: impose the first cut, then optimize the second over the simplex, whose extreme feasible points have support at most two. Strict comparison can be handled by imposing any sufficiently small positive common margin.

## Sorting and the universal maximum

At fixed number a of ones and z=m−a zeros, swapping any adjacent 01 into 10 increases B and Q strictly. The local inversion contributes +1, prior ones acquire a zero farther away, and subsequent zeros acquire a one farther away; all changes nonnegative since w_d is nondecreasing. The endpoints remain strong. Therefore the unique best word for every positive partner is the sorted block 1^a0^z.

For this block, direct geometric summation gives
  Q=((2^a−1)(2^z−1)+1)/2,
  h=2^m−2^a−2^z+3, l=2^m−2^z+1.
Against a fixed partner with ratio r=l_C/h_C∈[1,2), maximize h+r l; equivalently minimize 2^a+(1+r)2^z. The discrete cost difference when moving one zero to the ones block is 2^a−(1+r)2^(z−1). Thus for odd m=2k+1 the unique best a is k+1; for even m=2k the best is k+1, with a=k also tying only at r=1. Consequently
  a_m=floor(m/2)+1, z_m=m−a_m
is a universal maximizing shore for every partner, and when both shores are free the unique maximizing pair is A_m*,C_n* of these sorted shapes (both optimal slopes >1). Their exact top H is the product formula above.

## Single-shore runner-up

At fixed partner r>1, every nonsorted word is dominated by at least one bubble-sort path to its sorted block. The best nonsorted word at fixed a,z is therefore the unique immediate predecessor of that block under bubble sorting: 1^(a−1) 0 1 0^(z−1), available when a,z>=2. Its objective loss (in units of partner h) is
  2^(a−1)+(1+r)2^(z−1)−2.
This follows by telescoping the inversion-weight changes and the lost bit weight. Comparing this with the two neighboring sorted block costs gives the exact second distinct value for r>1:
- even m=2k>=4: a changes from k+1 to k, with loss 2^(k−1)(r−1);
- odd m=2k+1>=5: a changes from k+1 to k+2, with loss 2^(k−1)(3−r);
- m=3: word 100 replaces 110, with loss 2r.
These losses are strictly smaller than a swap loss from the best block. All other block counts have greater loss by strict discrete convexity; nonsorted words at those counts are inferior. For completeness at r=1, odd m>=5 has the two neighboring sorted blocks as joint runner-ups, while even m has two maximal blocks, and the nearest nonsorted predecessors to them are the runner-ups (loss 3*2^(k−1)−2; only the a=z=2 predecessor available when m=4). At m=3 only the other word exists.

## The full two-shore runner-up and parity rule

Let (h_m,l_m) be the universal sorted optimum. A change on shore m with its partner at the optimum width n costs
  G(m|n)=
  2^(k−1)(l_n−h_n)  if m=2k>=4;
  2^(k−1)(3h_n−l_n) if m=2k+1>=5;
  2 l_n             if m=3.
The second distinct seam count is exactly
  H_max − min(G(m|n),G(n|m)).
Only one shore changes, to the sorted runner-up described above. To justify that no double perturbation can tie: replacing one nonoptimal shore by the universal maximum strictly increases unless its width is even and the other partner has ratio 1. The only ratio-1 word that can itself be the other shore's runner-up against an optimal partner is width3 word100; if the first width is even>=4, changing the first shore costs 2^(m/2), strictly below changing this width3 partner (2l_m). Thus no doubly changed tie is a global runner-up.

The minimum admits an exact parity dictionary:
- both widths even: G(2k|2l)=2^(k+l)−2^k; change the WIDER shore (either at equal width);
- both odd>=5: G(2k+1|2l+1)−G(2l+1|2k+1)=(2^(k+l+1)−4)(2^l−2^k), so change the wider shore;
- one even and one odd>=5: change the EVEN shore, because 3h_(2k)−l_(2k)=2*4^k−7*2^k+8>2^(k+1) for k>=2;
- width3 against any larger width: change the larger shore; both 3 tie.
This is an all-width even/odd transition, not a count of all attainable integers. It expresses exactly the endpoint gap in the marked two-shore gluing.

## Exact finite check

Enumerating all strong words through width 10, all ordered pairs of widths 3,...,9, and applying the seam formula confirms both top and second value. A reproducible direct check:
```js
function reg(B,m){let Q=0n;for(let i=0;i<m;i++)if(B>>BigInt(i)&1n)for(let j=0;j<i;j++)if(!(B>>BigInt(j)&1n))Q+=2n**BigInt(Math.max(0,i-j-2));return [1n+2n*Q,1n+B]}
function top(m){let a=Math.floor(m/2)+1,z=m-a;return reg((2n**BigInt(a)-1n)<<BigInt(z),m)}
function gap(m,[h,l]){if(m===3)return 2n*l;return 2n**BigInt(Math.floor(m/2)-1)*(m%2?3n*h-l:l-h)}
for(let m=3;m<=9;m++)for(let n=3;n<=9;n++){
 let [h,l]=top(m),[g,k]=top(n),M=h*g+l*k-1n,loss=gap(m,[g,k])<gap(n,[h,l])?gap(m,[g,k]):gap(n,[h,l]),mx=-1n,sc=-1n;
 for(let a=2n**BigInt(m-1);a<2n**BigInt(m);a+=2n){
  let [x,y]=reg(a,m);
  for(let b=2n**BigInt(n-1);b<2n**BigInt(n);b+=2n){
   let [p,q]=reg(b,n),v=x*p+y*q-1n;
   if(v>mx){sc=mx;mx=v}else if(v<mx&&v>sc)sc=v;
  }
 }
 if(mx!==M||sc!==M-loss)throw Error("seam "+m+" "+n);
}
```

This supplies a concrete transfer of the repunit convex gluing idea to Chan–Pak: the exact marked seam has a two-ray comparison cone, an order-convex sorted shape, and a parity-sensitive next layer with no search in width. Related archive concepts: the earlier Ferrers binary inversion board, the 1/8 wedge's cut-based comparison, and the mixed lattice trace that needs both coordinates. It does not imply that every odd integer occurs as a Hamilton-path count; that requires a different construction or a covering argument across these gaps.
