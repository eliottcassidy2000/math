# The ten-state optimal three-tone clock is unique and has sharp square-root stability

The [matched endpoint certificate](https://github.com/eliottcassidy2000/math/blob/b60eebe4beb423bd57f721141ce90d42cfa33bd3/research/littlewood-artin-three-tone-exact-continuous-endpoint.md) confines every exact optimal clock to the ten states of the [positive quadrature](https://github.com/eliottcassidy2000/math/blob/ebb9b991cd2f1514c70d034f445234e5c304650c/research/littlewood-artin-three-tone-ten-state-contraction-clock.md). Here we show that the weights are unique, even without a symmetry assumption. We also prove the sharp near-optimal stability exponent.

## No nonsymmetric weight freedom

Take the constant and the nine named real or imaginary Fourier readings in the replay. Their 10×10 evaluation matrix on the ten named states has nominal determinant of absolute value approximately 2082.85; integer elimination certifies it exceeds 2000. On the root box of radius 10^-11 each argument, hence each entry, changes by less than 10^-9, including fixed-point truncation. The determinant changes by at most 10!·10·10^-9, since all true entries and approximations have magnitude at most one up to negligible rounding. These observations therefore determine all ten masses from their values. The permuted quadrature supplies the solution, so it is the unique exact optimizer. This is a support-and-mass theorem, not just uniqueness among symmetric clocks.

## Stability and sharpness

Let ε>=0 be the phase window excess and η>=0 bound the absolute values of the demanded complex Fourier reports. Scale the time triangle back to the optimal horizon T. For each report scaling changes its value by O(ε), since the finitely many frequencies and the window are bounded. The dual separator G from the endpoint proof has expectation O(ε+η) and obeys G(x)>=c·dist(x,S)^2 on the optimal simplex, where S is the ten-state support and c>0 is fixed. Indeed the two interior types have positive definite Hessian. At an edge zero the inward derivative is positive and its tangential second derivative is positive, which imply the same quadratic lower bound locally. Compactness and strict positivity away from S give the global constant.

Nearest-point projection onto S moves the clock by O(sqrt(ε+η)) in Wasserstein-1, by the second moment bound and Cauchy–Schwarz. Each of the ten fixed readings changes by at most this order under projection. The invertible evaluation matrix then bounds the change in the masses by the same order. Scaling the phase triangle back changes transport by only O(ε). Thus the original clock lies within O(sqrt(ε+η)) of the unique optimum for small errors.

The exponent 1/2 cannot improve even for η=0. Replace the centered orbit by all permutations of (T/3+r,T/3−r,T/3), leaving the other two orbit formulas unchanged. The modified five-moment map is even in r and agrees with the original at r=0. Its Jacobian in (T,a,b,u,v) is invertible there by the original contraction proof. The implicit function theorem gives exact positive clocks with T(r)−T=O(r²), and with all five parameters changed by O(r²). A positive fraction of mass has moved order |r| from the original ten-state support. By optimality and uniqueness, T(r)>T for all sufficiently small nonzero r. Therefore the distance is at least a constant times sqrt(T(r)−T) along this exact family, and the stability estimate also forces the excess to be order r².

```js
const Q=10n**30n, h=Q/1000000n;
const X=[7988830158726786n,3380846624052047n,1300763749756514n,496293063050804n,360849794092053n].map(x=>x*(Q/10n**15n));
const R=[[499996,-1434570,-654517,-615640,977995],[24761,-849280,-555480,41046,766508],[-79799,-560850,-405656,-263562,205535],[-259,-226710,134012,5760,-133688],[145176,151514,-157512,27613,52056]].map(row=>row.map(BigInt));
const abs=x=>x<0n?-x:x;
function cs(x){
 if(abs(x)>17n*Q)throw Error('arg');
 let c=0n,s=0n,t=Q;
 for(let i=0;i<=140;i++){
  if(i%4===0)c+=t;if(i%4===1)s+=t;
  if(i%4===2)c-=t;if(i%4===3)s-=t;
  t=t*x/(BigInt(i+1)*Q);
 }
 return [c,s];
}

const [T,a,b]=X, atoms=[];
for(const t of [[0n,a,T-a],[b,b,T-2n*b],[T/3n,T/3n,T/3n]])
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j&&!atoms.some(([x,y])=>x===t[i]&&y===t[j]))atoms.push([t[i],t[j]]);
const reads=[[0,0,0],[0,2,0],[0,1,0],[1,1,1],[2,0,0],[1,-1,1],[2,2,0],[1,2,0],[2,1,0],[1,0,0]];
let A=reads.map(([i,j,s])=>atoms.map(([x,y])=>cs(BigInt(i)*x+BigInt(j)*y)[s]));
let p=1n,sgn=1n;
for(let i=0;i<9;i++){
 let j=i;while(!A[j][i])j++;
 if(i!==j){[A[i],A[j]]=[A[j],A[i]];sgn=-sgn;}
 for(let r=i+1;r<10;r++)for(let c=i+1;c<10;c++)A[r][c]=(A[r][c]*A[i][i]-A[r][i]*A[i][c])/p;
 p=A[i][i];
}
if(abs(A[9][9])<2000n*Q**10n)throw Error('determinant');
```

This is a statement about the finite three-tone readout, not the arithmetic spectrum.
