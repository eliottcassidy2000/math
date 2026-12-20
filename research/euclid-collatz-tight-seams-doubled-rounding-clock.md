# The tight-grid coincidence windows have two different rounding clocks

This uses the integer cuts from [the pinned rotating-grid source](https://github.com/pml777/collatz-cycle-bound/blob/8a52c111209fc8af79cc27784ad9edc4ef925fd7/paper/grid_bound.tex), with [Heraclitus's six-cell intersection](https://github.com/eliottcassidy2000/math/blob/5ab932e8aa9471585aa199b3d4a3c22b46a38193/research/heraclitus-collatz-tight-grid-coincidence-seams-through-level-20.md). In contrast with [Erdős's shared clock on the two-row intervals](https://github.com/eliottcassidy2000/math/blob/6f31811b50953c7565aba629783ebca460fa4c40/research/erdos-collatz-coincidence-seam-rounding-clock-level-20.md), adding the last named endpoint doubles the second rounding clock but does not change the first.

Write W=2^52, D=2^71, M=4W, r=3^(l−1). For every l≥6 the candidates on seam d form one ordinary integer interval, before separating it into parity classes. Its endpoints are

    base = (d+1) 3^l D
    x_min = base + floor((r a_d - c_d W)/M) + 1
    x_max = base + floor((r b_d - c_d W)/M),

where

    d     a_d               b_d              c_d
    0     32333986017994    70474892666042    2
    1    -140962717174266  -64748820791241    1

To recover the constants, use X=4x+1. Pull every destination cut back to X; its threshold is 2C/(W3^e)−1 and source thresholds are C/W. The identity C_j(i+q_j)=3C_j(i) makes all the normalized coefficients independent of parity and all their level dependence equal to r. At seam 0 the controlling lower cut is the tight *destination* and the upper cut is the medium *destination*. At seam 1 the controlling lower cut is the medium *source* and the upper cut is the tight *source*. These are the extreme slopes in the appropriate directions and their real thresholds already dominate at l=6 (compare the six bounds before flooring); hence they dominate thereafter, including any integer ties. The constants are the corresponding numerators at l=1 minus 12WD or 24WD. Taking the strict lower and inclusive upper, then substituting X=4x+1, gives the formula. The 780 parity/seam comparisons at levels 6 through 200 against the original six-cell evaluator all matched.

Subtract r(b_d−a_d)/M from the interval count. On seam 0 both endpoints are even, so r mod 2^53 suffices; on seam 1 the tight upper coefficient is odd, and a residue mod 2^54 is used. These clocks have **least** periods 2^51 and 2^52 respectively, not just bounds: multiplying the rounding error by M, the level-6 checks at half-period give
     
    seam 0:  8746158194006320 → -9268240315475664
    seam 1:  -505578311593091 →  8501620943147901.

The corresponding full-period checks return the original value. The elementary doubling identity v2(3^P−1)=v2(P)+2 for even P gives the stated periods as upper bounds, and failure at half of a power-of-two period proves minimality.

## Level 21 descent

At level 21 the tight interval sizes are 7,382,379 and 14,751,612: 22,133,991 additional candidates. The even and odd counts, in seam order, are (3,691,190, 3,691,189, 7,375,806, 7,375,806). All descend below D; respective 12-step-block upper bounds are (624,624,564,576). This adds one source level to the finite tight-grid exclusion. It says nothing about noncoincident slips.

Exact replay for the extra level, using the same affine jump principle as the earlier sweeps:

```js
const W=1n<<52n,M=4n*W,D=1n<<71n,l=21n,r=3n**(l-1n);
const a=[32333986017994n,-140962717174266n],b=[70474892666042n,-64748820791241n];
const floor=(x,m)=>x<0n?(x+1n)/m-1n:x/m;
const aa=[],bb=[];
for(let j=0n;j<4096n;j++){
 let x=j,k=1n; for(let t=0;t<12;t++) if(x&1n){x=(3n*x+1n)>>1n;k*=3n;} else x>>=1n;
 aa.push(k);bb.push(x);
}
for(let d=0;d<2;d++){
 const base=3n*r*D*BigInt(d+1),off=BigInt(d?1:2)*W;
 const lo=base+floor((r*a[d]-off),M)+1n,hi=base+floor((r*b[d]-off),M);
 const out=[];
 for(let e=0n;e<2n;e++){
  let n=0,max=0;
  for(let j=lo+(e-lo%2n+2n)%2n;j<=hi;j+=2n){
   let x=j,k=0; while(x>=D&&k<4096){const i=Number(x&4095n);x=aa[i]*(x>>12n)+bb[i];k+=12;}
   if(x>=D)throw Error(String(j)); n++;if(k>max)max=k;
  }
  out.push([n,max]);
 }
 console.log(out);
}
```

### Level 22 extension

The exact same replay with l=22 checks 66,401,975 additional candidates: 22,147,138 on the first seam and 44,254,837 on the second. The four counts are (11,073,569, 11,073,569, 22,127,419, 22,127,418), and the block-end bounds are (624,636,576,576). Thus tight-grid coincidences are excluded through level 22. The bound 636 is a block-end bound, not a claim about the latest first crossing.
