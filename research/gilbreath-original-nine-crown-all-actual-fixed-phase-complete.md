# All nine original crown cells on actual consecutive primes in the fixed phase

The last absent original accepted type **3623615436** has now been found:
```
x=5091332003248531
j=2204039828246
x≡271 mod2310.
```
The consecutive prime offsets and actual primes are
```
0:5091332003248531
6:5091332003248537
18:5091332003248549
22:5091332003248553
28:5091332003248559
40:5091332003248571
42:5091332003248573
52:5091332003248583
60:5091332003248591
66:5091332003248597
78:5091332003248609
```
All eleven sites were independently trial-divided by every prime up to 71353570 (4,192,923 primes). Their fourth difference row is 111111, with literal label1, as required. The five omitted wheel offsets 10,12,36,46,76 have respective explicit prime divisors 19,13,17,29,23. The other omitted even sites are killed by 3,5,7,11; odd sites give even integers. The root index is in guard residue class 193163 modulo 2,800,733. This is a proof by exact finite integer arithmetic, not probable-prime evidence.

## Completed original board

Combining [Shannon's original scan](https://github.com/eliottcassidy2000/math/blob/dac9fc13bfd611d7f7d5719e3c02023b8999b6be/research/shannon-gilbreath-original-crown-primes-5p775-trillion.md), [the first new accepted edge](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md), and [the two subsequent accepted edges](https://github.com/eliottcassidy2000/math/blob/75a506847482d11d3d875f35aafebe6b40744c71/research/gilbreath-actual-fixed-phase-crown-three-torsion-completed.md) now completes the entire original 3×3 crown:
```
tape         exact root           fourth row   literal label
3263453436    127405557782851      111111       1
3263615436    308138266721941      111111       2
3263633436      3116248935301      113111       0
3245453436     48770735955751      111111       2
3245615436       224845326361      131111       0
3245633436       342251757811      111111       1
3623453436      1192487514181      131111       0
3623615436   5091332003248531      111111       1
3623633436         2420506051      111111       2
```
All nine are actual consecutive-prime blocks and all nine roots have the **same original wheel phase 271**. Thus each of the six nonzero label corners of the original hexagon and each of the three zero label rejected corners is realized unconditionally on integer primes. The all-ones accepted subset is the intended alternating six-row three-shore incidence presentation; it has the single order-three Smith defect. This is separate from [the other six-tape actual theta](https://github.com/eliottcassidy2000/math/blob/c3e7547afd7c5d18349fc86f7364bb55412d2808/research/euler-gilbreath-actual-fixed-phase-minimal-six-tape-theta.md) which was completed earlier.

**Integer additive placement** of these roots into a common translated row/column array is not claimed; neither is a proof of Gilbreath's infinite leading-one property. The finite original crown occurrence problem, however, is closed.

## Search and exact certificate

The target is the site-swap companion of 3263615436, but the [local conjugacy height barrier](https://github.com/eliottcassidy2000/math/blob/3f9a3d8a1c654bf521ebbeb0a1341242d6aa4189/research/gilbreath-missing-crown-pair-local-conjugacy-height-barrier.md) prevents transporting the same root by a low-height canonical CRT involution. Instead search independently in the 304 five-guard CRT classes mod2,800,733. After earlier scans ended at j=10^12, the actual witness was found in the continuation j≥10^12 with 898,622 retained-site sieve survivors through197, 50,638 through1030, and 77,672 individual base-two tests. Exact division then certified all sites. Independent trial audit:
```js
const x=5091332003248531,P=[0,6,18,22,28,40,42,52,60,66,78],holes=[10,12,36,46,76],guard=[19,13,17,29,23];
if(x%2310!==271||!holes.every((o,i)=>(x+o)%guard[i]===0))throw Error("phase or guard");
const cap=Math.floor(Math.sqrt(x+78)),s=new Uint8Array(cap+1);let count=0;
for(let p=2;p<=cap;p++)if(!s[p]){
 count++;if(P.some(o=>(x+o)%p===0))throw Error("not prime");
 if(p*p<=cap)for(let q=p*p;q<=cap;q+=p)s[q]=1;
}
if(cap!==71353570||count!==4192923)throw Error("cutoff");
let row=P.slice(1).map((x,i)=>(x-P[i])/2);for(let i=0;i<4;i++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
if(row.join("")!=="111111")throw Error("row");
```
The scan uses the [guarded target loop](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md), with target P, holes, five guards, modulus2,800,733, and all 304 fully guarded CRT classes computed in the usual way. The hit is not asserted to be the least root outside or inside the search interval before j=10^12.

The original six accepted and three rejected cells now have genuine prime adjacency rather than pointwise prime masks. This is the exact finite test at the intersection of the prime-wheel/1/8 wedge, Rule90 second-moment parity and Ferrers marked integral gluing. It closes the actual finite original-crown realization problem without making a broader unproved prime assertion.
