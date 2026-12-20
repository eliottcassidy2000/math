# The two elliptic 60-word blocks are the same Hamming code

[Kaczynski's factorization](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) separates the interval factor P from a signed pure-five corner Q. In fact P=Q for a stronger reason: one signed permutation identifies their entire 60-word codes. This identifies the metric of any tuple of optima in those sectors, not only the pair-distance histogram. It does not identify the generators or the marked elliptic points.

For the interval sign word u in cyclic order, take v_i=s_i u_{p_i}, with indices starting at zero:

    p = 0 5 4 9 8 3 2 7 6 1  10 15 14 19 18 13 12 17 16 11
    s = + + + + + - - - - +   -  -  -  -  -  +  +  +  +  -

The pure-five edge maps and loss signs are those defined in the [degeneracy calculation](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md). The following certificate checks the map on all 60 cyclic intervals of lengths 9, 10, 11, and checks there are exactly 60 words with loss pair (2,2). The signed permutation preserves Hamming distance, complements and all signed-coordinate Gram matrices of tuples. In the polynomial of the preceding note, the corner and interval contributions thus use the very same factor P(z³).

~~~js
const p=[0,5,4,9,8,3,2,7,6,1,10,15,14,19,18,13,12,17,16,11];
const flip=[0,0,0,0,0,1,1,1,1,0,1,1,1,1,1,0,0,0,0,1];
if(new Set(p).size!==20) throw Error("not a permutation");
function loss(word,tripling) {
  let count=0;
  for(let i=0;i<20;i++) {
    const a=i%2, b=i>>1, j0=a+(tripling?3:1);
    const j=2*((b+(tripling?1:4))%10)+(j0%2);
    count+=((word>>i)^(word>>j)^(j0>>1))&1;
    if(count>2) return count;
  }
  return count;
}
const words=new Set();
for(let l=9;l<=11;l++) for(let r=0;r<20;r++){
  let w=0;
  for(let i=0;i<20;i++) w|=((+((p[i]-r+20)%20<l))^flip[i])<<i;
  if(loss(w,false)!==2 || loss(w,true)!==2) throw Error("map");
  words.add(w);
}
let count=0;
for(let w=0;w<(1<<20);w++) if(loss(w,false)===2 && loss(w,true)===2) count++;
if(words.size!==60 || count!==60) throw Error("not onto");
~~~

A second comparison makes the scope precise. Two distance comparisons sharing one orientation have zero covariance: conditional on that orientation every other arc bit is fair by reversal, making each conditional mean W/2. Yet the three comparisons around a triangle are not independent. For independent signed words X,Y,Z with weights w_i, use centered distances D_XY−W/2=−(1/2)∑w_i X_iY_i. With M_ij=√(w_i w_j) E[X_iX_j], expanding gives

    E[(D_XY−W/2)(D_YZ−W/2)(D_ZX−W/2)] = −tr(M³)/8 < 0.

M is positive semidefinite with positive trace, so strictness is automatic. In the independent block decomposition mixed entries of M vanish, so the triangular moment adds by block. This triangle reads a joint dependence missed by examining the covariance of two distances. But even it cannot distinguish interval and corner: the explicit signed relabeling preserves it. For the arithmetic interpretation one must keep which coordinate is which (or retain the marked generator edges).
