# One scalar reads the unordered lag-isogeny pair, but not its sign

For the smooth [dihedral tournament lag](https://github.com/eliottcassidy2000/math/commit/733a8572db7a538089d5da1e05b701627822bb33), write \(w=(h-1/h)^2\) and \(B=w+16/w\) over the odd field (characteristic at least five). On the sign-preserving four-lag quotient, \(w\) is the coordinate. The marked isogeny move \(m(h)=(h+1)/(h-1)\) sends \(w\) to \(16/w\), since \(m-1/m=4h/(h^2-1)\). Thus \(B\) reads the full geometric dihedral orbit. More precisely, equality of \(B\) forces either identical \(w\) or the reciprocal partner \(16/w\), by the quadratic \(X^2-BX+16=0\). Equality of \(w\) forces equality of \(h\) up to \(h\mapsto-h,1/h\), by the quadratic for \(h^2\).

The Legendre curve of parameter \(1-h^{-2}\) has \(j=256(w+1)^3/w\). The unordered \(j\)-pair at \(h,m(h)\) therefore has
\[
 j_1+j_2=256 B^2+784 B-6656,\qquad j_1j_2=4096(B+17)^3.
\]
For the sum use \(w+w'=B,\ ww'=16\) with \(w'=16/w\); for the product use \((w+1)(w'+1)=17+B\). This supplies a single exact scalar register and a marked binary lift. The equal-\(j\) condition is
\[
 j_1-j_2=256(w-w')(B+47/16)=0.
\]
The branch values \(w=\pm4\) correspond to \(B=\pm8\). The additional value \(B=-47/16\) gives an equal-\(j\) pair *without* geometric orbit shortening when its two roots are distinct. Their discriminant is \(-14175/256=-7(45/16)^2\). For fields of characteristic not \(2,3,5,7\), the additional branch therefore has two distinct \(w\)-values in the ground field exactly when \(-7\) is a square there. A rational \(w\) still needs an actual rational lift \(h\): for odd fields this is equivalent to both \(w\) and \(w+4\) being squares (allowing zero), since \(h-1/h\) and \(h+1/h\) can be reconstructed as their roots with product relation \((h+1/h)^2-(h-1/h)^2=4\). Thus the coarse register erases a lift condition as well as the marked sign. These are finite-field character and graph identities, not an inference about BSD rank.
