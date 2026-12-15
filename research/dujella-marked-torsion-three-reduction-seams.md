# Equal-order reductions, three marked doubling seams

Use the first curve and torsion roster in [Dujella's table](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html). Modulo 53, 59 and 73 the curve is smooth and has 64 points in each case. The kernels of doubling iterates, starting at k=1, distinguish three groups:

| p | |ker 2|, |ker 4|, |ker 8|, |ker 16|, |ker 32| | Group | Marked rational order-eight points with a local half |
|---:|---|---|---:|
|53|4,16,32,64,64|C4 × C16|8 of 8|
|59|4,8,16,32,64|C2 × C32|4 of 8|
|73|4,16,64,64,64|C8 × C8|0 of 8|

The counts identify the elementary divisors by successive binary growth. At 59 the locally divisible points are exactly those whose x-coordinates are 2452514160 and 9535415580 (both signs). Furthermore, among the two marked order-four pairs, the pair at x=3221002560 has halves at 59 while the pair at 1471049760 does not. Each nonempty half fiber has four points. At 11 the full group is C2 × C8 and none of the marked order-eight points has a half, so none has a rational half: any such rational half would be a rational point of order 16, and its reduction would have to solve that equation.

A broader explanation avoids reading all marked points separately. At good odd primes the rational 2-primary torsion injects. If G is the finite group and H the reduction of rational C2×C8, the marked read is the restriction H→G/2G: zeros, not cardinality or a timeout, are exactly the points with halves. At 53 every order-eight element of C4×C16 belongs to 2G if both its coordinates are even; the explicit mark checks certify this for these eight points. At 59 any embedded C2×C8 selects four divisible order-eight points: the independent involution must have nonzero C2-coordinate, so translation by it swaps the two classes. At 73 every element of 2G has order at most four. In particular the group type matters, but marked labels are still required to name the surviving half of the 59 packet.

The transfer back to the [Petersen torsion frames](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/05-knowledge/results/petersen_dodecahedral_torsion_frames_20261213.md) and the [shared-middle Gilbreath calculation](https://github.com/eliottcassidy2000/math/blob/d6ce9d175930c2c5eea910559ec44a0dc723e174/research/gilbreath-centered-gcd-shared-middle-join.md) is a proof operation: keep the boundary map and the fiber labels, not a scalar total. The [Aggarwal–Morolia preprint](https://hexagonmath.org/2612.01866v1) instead uses jointly chosen integer forms to reduce lattice rank; this tiny quotient is an example of exact early compression, not an application of its complexity theorem. In the spirit of [Big O Speedrun](https://bigospeedrun.com/), count a verified decision procedure separately from a new bound on the underlying open problem.

## Replay
~~~js
const A=-15745932530829089880n,B=24028219957095969426339278400n;
function census(cap) {
const r=[]; for(let p=3;p<=cap;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
 const big=x=>Number((x%BigInt(p)+BigInt(p))%BigInt(p)),m=x=>(x%p+p)%p, a=big(A),b=big(B),e=4n*BigInt(a),f=4n*BigInt(b);
 if(!big(e*e-16n*e**3n-4n*f-432n*f*f+72n*e*f))continue;
 const inv=new Array(p);inv[1]=1;for(let x=2;x<p;x++)inv[x]=m(-Math.floor(p/x)*inv[p%x]);
 const qu=inv[4%p],u=qu;
 const E=[];
 let roots=Array.from({length:p},()=>[]);for(let y=0;y<p;y++)roots[m(y*y)].push(y);
 for(let x=0;x<p;x++)for(let y of roots[m(x*x*x+u*x*x+a*x+b)])E.push([x,y]);
 const dou=P=>{if(!P||!P[1])return null;
 let [x,y]=P,s=m((3*x*x+2*u*x+a)*inv[m(2*y)]),X=m(s*s-u-2*x);
 return [X,m(s*(x-X)-y)]};
 let fks=[1,1,1,1,1,1,1,1,1];for(let P of E){for(let j=1;j<fks.length;j++){P=dou(P);if(!P){for(let k=j;k<fks.length;k++)fks[k]++;break}}}
 let marked=[];if([11,53,59,73].includes(p)){
 for(let [x,y] of [[-1236230160n,203972501847720n],[2132310660n,12167787556920n],[2452514160n,12747996298920n],[9535415580n,860741285907000n],[1471049760n,63627110794920n],[3221002560n,-82025835631080n]]){
 let P=[big(x),big(y+x*0n)];P[1]=m(P[1]+P[0]*inv[2]); let Q=P,j=0;while(Q){Q=dou(Q);j++}let o=0;for(let X of E){let Y=dou(X);if(Y&&Y[0]===P[0]&&Y[1]===P[1])o++}marked.push([String(x),j,o]);
 }}r.push([p,E.length+1,fks,marked]);
} return r
}

console.log(census(75).filter(([p])=>[11,53,59,73].includes(p)));
~~~
