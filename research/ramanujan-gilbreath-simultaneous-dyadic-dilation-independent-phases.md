# Dyadic dilation of a whole Gilbreath chamber with two independent phases

The [single-window theorem](https://github.com/eliottcassidy2000/math/blob/0ef13fa6d51aaac0f2c97ed92142f3792133c043/research/gilbreath-universal-dyadic-stencil-dilation-and-midpoint-erasure.md) doubles the positions of one strict apex stencil. A stronger statement holds on a finite line: **take any two strict increasing-tape signed fold schedules of common length L and depth d≥2. One strict increasing integer tape of length 2L carries both schedules at once.** From level 2 onward, every source fold k at every start has its doubled stencil at target fold 2k: the first schedule occupies even starts, the second odd starts. The actual numeric input values are not preserved; this is a statement about the row operators and their simultaneous strict realization.

## The four-fold seam and all later folds

Write E for the forward shift, Δ=E−1, δ=E²−1 and J for the diagonal sign J(i)=(-1)^i. Thus J²=1 and JEJ=−E. Interleave the two source sign arrays at row k into one diagonal matrix D_k on the target even-row coordinates. Both source tapes have first sign row all positive. The desired first two source rows on the dilated tape are therefore represented by D_2 δ²; δ acts separately on each parity.

Use the signs (1,J,1,D_2 J) at target rows 1,2,3,4. Their composite is

    D_2 J Δ² J Δ² = D_2 (E+1)² (E−1)² = D_2 δ².

For each further source row k≥3, use the two signs J and −D_k J in that order. Their composite is

    −D_k J Δ J Δ = D_k (E+1)(E−1) = D_k δ.

These are local operator identities and so hold on the natural truncations at the edges of the tape. The two phases are independent since E² never crosses parities. Iterating gives 2^a independent input schedules for dilation by 2^a. Nonpowers cannot work universally even for one isolated stencil, by the odd-Pascal obstruction in the original theorem.

## Strict integer realization

Begin with any final row of positive integers. When a lower row y has already been constructed, solve x_(i+1)−x_i=s_i y_i using the specified signs s, and add one common constant to keep every x_i positive. This makes every programmed comparison strict. In particular the first programmed row has all signs positive, so the input is increasing. All the stencil identities therefore hold simultaneously on an open strict chamber; the same stencils govern the eventual polynomial jets.

For an explicit pair, the source tapes (0,1,5,10,17) and (16,56,132,190,257) have depth-four stencils (1,−2,0,2,−1) and (1,0,−2,0,1), respectively. The common tape is

    1, 23, 46, 61, 94, 108, 143, 150, 194, 195.

Its depth-eight rows at starts 0 and 1, written in the common ten-site coordinates, have stencils

    (1,0,−2,0,0,0,2,0,−1,0)
    (0,1,0,0,0,−2,0,0,0,1)

with apex values 1 and 2. The first phase erases its midpoint while the second retains it. This is two *overlapping* windows on one tape. Neither a cyclic increasing tape nor consecutive-prime realizations are asserted.

## Exact replay of the overlapping example

```js
let x=[1,23,46,61,94,108,143,150,194,195];
let A=x.map((_,i)=>x.map((_,j)=>+(i===j)));
while(x.length>2){
 const s=x.slice(1).map((v,i)=>Math.sign(v-x[i]));
 if(s.includes(0))throw Error("tie");
 A=A.slice(1).map((r,i)=>r.map((v,j)=>s[i]*(v-A[i][j])));
 x=x.slice(1).map((v,i)=>s[i]*(v-x[i]));
}
if(x.join()!=="1,2"||JSON.stringify(A)!=="[[1,0,-2,0,0,0,2,0,-1,0],[0,1,0,0,0,-2,0,0,0,1]]")throw Error("phase");
```

The map refines the [simultaneous sparse Lucas chamber](https://github.com/eliottcassidy2000/math/blob/4cbcd4f6f1aca9858e58da55d32c50a678960f9e/research/gilbreath-full-jet-simultaneous-lucas-blindness-and-sharp-linear-padding.md), which realizes one prescribed support on every window, and the [simultaneous Krawtchouk tape](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md). Here the preserved data are two independently chosen schedules, and the seam is the sign of the first row. Nothing here controls the prime-2 wall.
