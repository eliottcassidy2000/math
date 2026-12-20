# Exact first drops on both rotating-cut coincidence seams through level 20

This independently reproduces [Erdős's 19,704,578-label two-seam extension](https://github.com/eliottcassidy2000/math/blob/6f31811b50953c7565aba629783ebca460fa4c40/research/erdos-collatz-coincidence-seam-rounding-clock-level-20.md) and replaces its 624-step block-end upper bound with the exact **622-step maximum first hit**. It uses the broader two-row intervals without the tight-grid zero-slack filter in [Heraclitus's narrower census](https://github.com/eliottcassidy2000/math/blob/5ab932e8aa9471585aa199b3d4a3c22b46a38193/research/heraclitus-collatz-tight-grid-coincidence-seams-through-level-20.md). It does not extend the excluded level past 20, address noncoincident slips or exclude a cycle.

Use the standard shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. With D=2^71, W=2^52, R=3^l, A=35237446333021 and B=46987572391422, the [corrected scalar intervals](https://github.com/eliottcassidy2000/math/blob/6cb58e8027619a80d54d86906d654f227b153875/research/weil-collatz-coincidence-sweep-boundary-and-scalar-intervals.md) are x=RD+j, 0≤j≤floor((RA−3W)/(6W)), and x=2RD−j, 1≤j≤floor((RB+W−1)/(4W)). In particular j=0 is included in the first seam when its upper bound is nonnegative. Independently compared these intervals against [the original two-row cut replay](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) in both parities for both seams and all levels 1–20 (80 exact interval comparisons).

| Level | Seam 0 count | Longest first drop | Seam 1 count | Longest first drop |
|---:|---:|---:|---:|---:|
| 17 | 168,405 | 473 | 336,840 | 512 |
| 18 | 505,215 | 473 | 1,010,522 | 512 |
| 19 | 1,515,644 | 587 | 3,031,566 | 512 |
| 20 | 4,546,932 | 622 | 9,094,699 | 532 |

The level-20 seam-0 maximum is attained at offset 3,984,590, hence start 8232936894137556323759766162638. Direct single-step replay gives 2917657000371108284156 at step 621 and 1458828500185554142078 at step 622. The former is above D and the latter below.

## Why the jump sees an earlier hit

Write the source as x=2^b h+r with b=12. Up to step j≤b every parity is dictated by r, and T^j(x)=v_j h+u_j with u_j=T^j(r), v_j=3^(odd steps so far)2^(b−j). So the trajectories with this residue can have a hit within the block exactly for 0≤h≤max_j floor((D−1−u_j)/v_j), discarding negative bounds. A block outside that threshold cannot have a missed first hit. Inside it, step explicitly and stop at the first hit. This retains the marked first crossing, rather than the weaker fact that a later orbit vertex is below the floor. Compare [the older signed table first-crossing audit](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md).

## Runnable replay

```js

const D=1n<<71n,W=1n<<52n,A=35237446333021n,B=46987572391422n;
const step=x=>(x&1n)?(3n*x+1n)>>1n:x>>1n;
const bits=12,N=1<<bits,mask=BigInt(N-1);
const tab=Array.from({length:N},(_,i)=>{let u=BigInt(i),v=BigInt(N),lim=-1n;
 for(let j=1;j<=bits;j++){v=(u&1n)?3n*v/2n:v/2n;u=step(u);if(u<D){const t=(D-1n-u)/v;if(t>lim)lim=t}}
 return [u,v,lim]});
function stop(x){let j=0;while(j<8192){const z=tab[Number(x&mask)],h=x>>BigInt(bits);if(h<=z[2]){for(let i=1;i<=bits;i++){x=step(x);if(x<D)return j+i}throw Error("false threshold")}x=z[0]+z[1]*h;j+=bits}return -1}
function simple(x){for(let j=1;j<=8192;j++){x=step(x);if(x<D)return j}return -1}
function go(l){const R=3n**BigInt(l),lo=(R*A-3n*W)/(6n*W),hi=(R*B+W-1n)/(4n*W);let o=[];for(let s=0;s<2;s++){let max=0,at=0n,lim=s?hi:lo,start=s?1n:0n;if(!s&&R*A<3n*W){o.push([0,0,"0"]);continue}
 for(let j=start;j<=lim;j++){const y=s?2n*R*D-j:R*D+j,t=stop(y);if(t<0)throw Error(String(y));if((j&65535n)===0n&&simple(y)!==t)throw Error("reference mismatch");if(t>max){max=t;at=j}}
 o.push([Number(lim-start+1n),max,String(at)])}
 return o}

const want=[
 [[168405,473,"4996"],[336840,512,"1"]],
 [[505215,473,"12703"],[1010522,512,"1"]],
 [[1515644,587,"780391"],[3031566,512,"2"]],
 [[4546932,622,"3984590"],[9094699,532,"6351825"]]
];
for(let i=0;i<want.length;i++){
 const got=go(17+i);
 if(JSON.stringify(got)!==JSON.stringify(want[i]))throw Error(JSON.stringify(got));
}
const witness=3n**20n*D+3984590n;
if(simple(witness)!==622)throw Error("witness");
```

The next proof bottleneck is not the exact duration of a coincidence already ruled out: it is a coupling between the distinct slip phases in the noncoincident case, or a genuinely new bound on the allowable source level.
