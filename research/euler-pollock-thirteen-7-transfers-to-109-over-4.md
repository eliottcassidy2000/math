# Thirteen 7-transfers guarantee the 27¼ Pollock band

If Q=x²+3y²>0 is represented with x≡y mod 2, 7^13 divides Q, and Q≤109a²/4, then the split-center chart has a representative with |x|<a and |y|<3a. This includes equality at 27¼, where [the six-direction mixed-637 bank](hadamard-pollock-sharp-mixed-637-window.md) cannot guarantee repair. Distinctness and nonzero tetrahedral terms are not claimed.

As in the [split-depth proof](euler-pollock-approach-outer-radius-with-split-depth.md), let θ=arg((13+3√−3)/14). Unit angles are taken modulo 60°. The first fourteen allocations of the 7 factors give the angles jθ, 0≤j≤13. Their cyclic ordering of j is

    0,3,6,9,12,1,4,7,10,13,2,5,8,11.

The gaps are g=3θ−60° and h=240°−11θ. To see the order and g>h, use 21.78°<θ<21.80°, for example by comparing tan at those two angles with 3√3/13 (the Taylor bounds through degree 7 for sine and degree 8 for cosine suffice). The exact angle g has cos g=683/686 and sin g=37√3/686 by cubing the rotation and subtracting 60°.

Let R=√Q/a. The admissible angular distance δ to the vertical on one side is  β<δ<α where
    α=arcsin(1/R), β=arccos(3√3/R)
for √27≤R≤√109/2. The length α−β is decreasing in R. At the largest R, sin α=2/√109, sin β=1/√109, and cos β=6√3/√109. Thus
```
sin(β+g)=(683+666)/(686√109)=1349/(686√109)<2/√109.
```
Since β+g and α are acute, α−β>g. The orbit of allocations therefore hits even a single open admissible arc under any overall rotation. If 1<R<√27 the vertical lower restriction is absent and the admissible width is larger; if R≤1 the vertical vicinity already works. Same parity is automatic in the Eisenstein chart. Changing direction preserves both first and third moments, hence both solid sums.

This is an explicit sufficient allocation depth, not a claim of minimal depth or universal target coverage.
