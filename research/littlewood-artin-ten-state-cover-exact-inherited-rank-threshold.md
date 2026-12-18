# The ten-state cover has an exact inherited-support cutoff at order 2m

For the m-fold cover of the [unique ten-state three-tone clock](https://github.com/eliottcassidy2000/math/blob/9d46cc7e0fe58fd1275738485d1a4d247d4eddf2/research/littlewood-artin-three-tone-unique-optimum-sharp-stability.md), the inherited addresses and weights are forced **already at harmonic order 2m**. At order 2m−1 one can delete at least 3m² addresses exactly. This is the sharp cutoff for the inherited support, improving the [general full-base-rank threshold](https://github.com/eliottcassidy2000/math/blob/8c1c9f2d858827df3af50224e087f3b09a257436/research/artin-cover-lift-sheet-weight-rigidity.md) of 2m+floor(2m/3) in this particular clock.

## A smaller nonsymmetric test in every sheet residue

Let H_j be the integer hexagon defined by max(|a|,|b|,|a−b|)<=j. Choose fractional representatives (x,y)=(r_1/m,r_2/m) for a frequency residue mod m. If 0<y<x<1, the integer pairs (i,j) for which (i+x,j+y) lies in H_2's continuous hexagon are exactly
```
−2<=i,j<=1,     −2<=i−j<=1.
```
That one polygon has twelve lattice points. The reverse inequality x<y transposes its two coordinates, and boundary fractional positions contain the corresponding open-chamber set by closure. The base ten-state support is invariant under swapping coordinates.

Ten characters from this polygon give an invertible complex evaluation matrix on the ten base states, as verified below by Gaussian-integer determinant elimination. The nominal determinant modulus exceeds 15000; across the isolated root box the entries perturb by less than 10^-9 and the permutation determinant expansion bounds the change by less than one. Thus every sheet residue at order 2m already gives full base rank. Apply the block Fourier argument of the inherited-support theorem: in a nonzero residue all sheet Fourier coefficients vanish; in the zero residue the base total masses equal the exact quadrature weights. Fourier inversion forces each site to have its original mass. This also brings the order m^-2 one-hole leakage bound down to order 2m, because the two chamber banks have fixed finite inverse norms.

## Exactly one order below, whole sheets can disappear

At order 2m−1 uniform lifting only asks the base quadrature to kill H_1: the surviving names divisible by m belong to that bank. It has six nonconstant characters, or six real constraints after conjugation, plus normalization. On the same ten addresses the original weights are feasible. An extreme point of this finite nonnegative linear system has at most seven positive masses (otherwise the corresponding columns have a nonzero null vector and one can perturb both ways). Uniformly lift that thinner base law. All H_(2m−1) moments vanish and at most 7m² inherited sites are occupied. This does not assert that seven base sites are necessary or that new addresses are forbidden.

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

const reads=[[-2,0],[-2,-2],[0,1],[-1,-2],[1,1],[0,0],[1,0],[-1,0],[-1,-1],[0,-1]];
let A=reads.map(([i,j])=>atoms.map(([x,y])=>cs(BigInt(i)*x+BigInt(j)*y)));
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const sub=([a,b],[c,d])=>[a-c,b-d];
function div([a,b],[c,d]){const den=c*c+d*d,u=a*c+b*d,v=b*c-a*d;
 if(u%den||v%den)throw Error("not exact");return [u/den,v/den];}
let p=[1n,0n];
for(let i=0;i<9;i++){
 let j=i;while(A[j][i].every(v=>v===0n))j++;
 if(i!==j)[A[i],A[j]]=[A[j],A[i]];
 for(let r=i+1;r<10;r++)for(let c=i+1;c<10;c++)A[r][c]=div(sub(mul(A[r][c],A[i][i]),mul(A[r][i],A[i][c])),p);
 p=A[i][i];
}
if(A[9][9].every(v=>abs(v)<15000n*Q**10n))throw Error('determinant');
```
