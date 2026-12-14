# The actual-prime wheel raises the mod-six delayed-carry cap from three to five

The [integer delayed-carry construction](https://github.com/eliottcassidy2000/math/blob/b059958cad78a0e0d6171f4fb796c116e49f332a/research/gilbreath_sharp_bounded_right_tape_delayed_odd_place_split_20261214.md) attains right half-gap cap 3 for one hidden period of six at every depth. For actual consecutive-prime windows with all primes above 13, the same problem has a uniform, strictly larger lower bound:

**For every depth \(d\ge3\), the largest right half-gap must be at least 5. This bound is exact at depths 3, 4 and 5**, witnessed below by actual consecutive-prime pairs. No optimal cap at larger depths is claimed.

The two windows agree in all prime labels modulo 12, share an exact length-\(d\) right half-gap tape, and have left seeds separated by six. Their first \(d-2\) left comparisons are strict and agree. They straddle at the next comparison, and both final apices are positive, exactly one divisible by three. This is the actual-prime analogue of the cited integer test, not a result about the prime-2 wall.

## An exact wheel exclusion at arbitrary depth

If the maximum right half-gap is \(H\le4\), every right-edge driver is at most four, and its positive-depth entries at most three. During the shared strict prefix the higher left value is at least seven, so the two values cannot both be below the driver. Both comparisons must be subtractions, preserving the order and the difference of six. If the lower left height just before the straddle is \(v\), and the last two drivers are \(A,b\), the two final values are
\[
 |A-v-b|,\quad |v+6-A-b|,\qquad 1\le v<A.
\]
Hence the only three possible triples \((A,b,v)\) with cap four are \((2,2,1),(3,1,1),(3,2,2)\). Given the right tape and \(v\), the starting lower seed is exactly \(v\) plus the sum of the first \(d-2\) drivers.

All top prime labels, including each candidate preceding prime before the right tape, must be units at \(2,3,5,7,11,13\). Enumerate the paths with steps \(2h\) for \(1\le h\le4\) in that wheel. Use period 60,060 to also retain the label mod 12. The strict cutoff is finite uniformly in the actual size of the primes: a right-tape path cannot cross a gap between two consecutive allowed wheel residues greater than eight. In one cyclic wheel this leaves at most **41 steps** in a connected section. The enumeration explicitly checks this by exhausting all paths from every unit residue, throwing rather than truncating if any extends beyond 42. For each proposed fold, separately check whether the two possible preceding prime residues are units, and record their availability keyed by right tape, \(v\), and start label mod 12. **The two preceding primes may be in entirely different wheel classes**; only the modulo-12 label and shape coincide. A check that required them to have a common wheel position would not be enough. In fact the only shapes with even one possible preceding prime have length three; both surviving flags are for the larger seed. The cap-three run traverses 82,370 wheel paths and the cap-four run 1,890,488, counting the empty starting path. This is an exclusion from congruences alone; it does not assume that admissibility implies prime existence.

## Attainment on actual consecutive primes

| Depth | Prime windows | Common right tape |
|---|---|---|
| 3 | 8513,8521,8527,8537,8539 and 19661,19681,19687,19697,19699 | 3,5,1 |
| 4 | 17891,17903,17909,17911,17921,17923 and 77447,77471,77477,77479,77489,77491 | 3,1,5,1 |
| 5 | 621583,621611,621617,621619,621629,621631,621641 and 1131307,1131323,1131329,1131331,1131341,1131343,1131353 | 3,1,5,1,5 |

In each case the driver starts at three and then stays at two. The low seed is \(2d-2\), the high seed six more. Their last positive apices are one and three. Trial division verifies consecutiveness, not just the listed prime offsets.

The archive bridge is the [partial prime wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/4b0ac6092da7391abd9401e773b60c73f6e45554/cards/marked-ray-escape/gilbreath-geometric-partial-wheel-count.md) and the [exact residue-interval update](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md): label the source and the right tape before projecting to an apex. This separates depth-uniform arithmetic incompatibility from a finite prime search.

## Exact replay

~~~js
const W=60060,Q=[2,3,5,7,11,13],ok=i=>Q.every(p=>i%p),canon=x=>((x%12)+12)%12;
function check(H){const seen=new Map;let n=0,max=0;const GO=(u,t,U)=>{if(t.length>42)throw Error("wheel");n++;max=Math.max(max,t.length);if(t.length>=3){let a=t,dr=[];while(a.length){dr.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}const A=dr.at(-2),b=dr.at(-1),S=dr.slice(0,-2).reduce((x,y)=>x+y,0);for(let v=1;v<A;v++){let x=Math.abs(A-v-b),y=Math.abs(v+6-A-b);if(!x||!y||((x%3===0)===(y%3===0)))continue;const lo=v+S;
for(let k=0;k<2;k++)if(ok(U-2*(lo+6*k))){let key=t.join()+"/"+canon(U-2*lo)+"/"+v;seen.set(key,(seen.get(key)??0)|(1<<k));}}}
for(let h=1;h<=H;h++)if(ok(u+2*h))GO(u+2*h,[...t,h],U);};for(let i=1;i<W;i++)if(ok(i))GO(i,[],i);const both=[...seen].filter(([,v])=>v===3);return {H,n,max,patterns:seen.size,both:both.length,samples:both.slice(0,12)};}
const r=[check(3),check(4)];
if(r[0].n!==82370||r[0].max!==18||r[0].both||
   r[1].n!==1890488||r[1].max!==41||r[1].both||r[1].patterns!==2)throw Error(JSON.stringify(r));

const F=[
 [[8513,8521,8527,8537,8539],[19661,19681,19687,19697,19699]],
 [[17891,17903,17909,17911,17921,17923],[77447,77471,77477,77479,77489,77491]],
 [[621583,621611,621617,621619,621629,621631,621641],[1131307,1131323,1131329,1131331,1131341,1131343,1131353]]
];
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;};
const gap=a=>a.slice(1).map((q,i)=>(q-a[i])/2);
for(const [P,Q] of F){
 for(const p of [P,Q]){let v=[];for(let x=p[0];x<=p.at(-1);x++)if(prime(x))v.push(x);if(v.join()!==p.join())throw Error('consecutiveness');}
 if(P.some((x,i)=>(x-Q[i])%12))throw Error('prime labels');
 let [x,...U]=gap(P),[y,...V]=gap(Q);
 if(Math.abs(x-y)!==6||U.join()!==V.join()||Math.max(...U)!==5)throw Error('tail');
 while(U.length){let a=x-U[0],b=y-U[0],sign=a*b;
 if(U.length>=3&&sign<=0||U.length===2&&sign>=0)throw Error('strict comparison');
 x=Math.abs(a);y=Math.abs(b);U=U.slice(1).map((z,i)=>Math.abs(z-U[i]));}
 if([x,y].sort().join()!=='1,3')throw Error('apices');
}
~~~
