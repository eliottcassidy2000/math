# All-lie asymptotics for the 20-word language: exact slope and forced modular correction

This extends [Euler's six-word period-three construction](https://github.com/eliottcassidy2000/math/blob/922596c1918f8950a03ad2c0f12de959b34ef82d/research/gilbreath-row160-all-lies-exact-period-three.md) and the [four-lie 3-to-5 column grammar](https://github.com/eliottcassidy2000/math/blob/08cf01e5d0d14acb12597f4eeb0961eb2cee9f92/research/gilbreath-four-lie-five-circuit-column-grammar.md). The six-point balanced 3|3 design has a finite 20-point analogue with an exact asymptotic slope, but its marked four-space forces a new period obstruction.

## Parity-corrected cut bound

For any 2m binary codewords at odd distance d, split by parity of their weights. At least m(m-1) pairs have the same parity; they must have distance at least d+1. Each coordinate separates at most m^2 pairs. Thus length is at least
    ceil(((2m-1)d + m-1)/m).
For the six affinely independent row160 words this yields ceil((5d+2)/3)=ceil((10t+7)/3) for d=2t+1. Combined with Euler's three bases and ten-cut block, this is the exact formula at every t. It gives 3,6,9,13,16,19,... (the displayed [t=1 mod3]-only correction in the earlier note misses the t=0 mod3 class, although the listed sequence and base constructions are correct).

For row155, m=10, so f(d)>=ceil((19d+9)/10). This holds for arbitrary fixed binary reads. For linear physical reads, the two complementary planes give a stronger congruence correction:
    f(d) >= ceil((19d+9)/10) + [d=9,19,29 mod40]       (d odd).
Proof: append parity to any putatively tight bank with d+1=D a multiple of10. Its new length is 19D/10, all 20 words at distance at least D, so the distance sum forces exact distance D on every pair. Append D/10 common zero coordinates; the new length is 2D. On the marked four-space (the difference set of the two complementary planes covers all its nonzero vectors), every nonzero vector then has weight D. Hence all nontrivial Fourier coefficients of the column multiplicities vanish, and the sixteen column types have equal multiplicity D/8. Integrality forces 8|D. Combined with 10|D this requires 40|D, giving the three excluded odd residues. In particular d=9 has lower19, achieved by the explicit earlier bank. This makes the factor40 a forced integral comparison scale, not a numerical coincidence.

## A uniform balanced read design exists

Let f(d) be the minimum fixed linear XOR bank on the row155 actual word set. The lower asymptotic slope 19/10 is attainable, despite four named additive relations. Represent each word in the actual basis of 15 independent differences (reference word is zero):
    0 1 2 4 8 14 16 32 64 96 128 256 512 1024 1216 2048 4096 8192 16384 16400
Every physical cut is a 15-bit coefficient mask; if its weight on the 20 words is10, it separates exactly100 pairs. Name the position classes:
    A=[2,3,4,5], B=[7,9], X=[8], Y=[0],
    L=[10,13,14], R=[6,18,19], F=[1,11,12,15,16,17].
The four source circuits are A, B union X union Y, L union X, R union Y. Permute each class independently, exchange X with Y simultaneously with L and R, and quotient by complement of the entire cut (which changes no pair distance). The 6,004 balanced masks fall into 20 orbit types. The following integer multiplicities on ten types give one explicit uniform block:
    representative class counts (A,B,X,Y,L,R,F) : mask count : repeats per mask
    0,2,0,0,0,2,6 : 6 : 360
    4,0,0,0,0,0,6 : 1 : 540
    2,1,1,0,3,0,3 : 240 : 18
    4,1,1,0,1,0,3 : 240 : 9
    4,2,0,0,2,2,0 : 9 : 60
    4,2,0,0,0,0,4 : 15 : 108
    2,0,0,0,2,2,4 : 810 : 8
    4,0,0,0,2,2,2 : 135 : 12
    2,1,1,0,1,2,3 : 2160 : 7
    2,2,0,0,2,2,2 : 810 : 8
The representative is canonicalized under the shore exchange and global complement, as in the replay below. Total reads=41,040 and **every one of the 190 pairs has distance21,600**. Exact pairwise verification is supplied below. This is a high-period construction, not a claim of shortest uniform block.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const cats=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]];
const swap=[0,1,3,2,5,4,6];
const key=t=>{let c=t.map((x,i)=>cats[i].length-x);return [t,swap.map(i=>t[i]),c,swap.map(i=>c[i])].map(a=>a.join("")).sort()[0]};
const types=[[[0,2,0,0,0,2,6],360],[[4,0,0,0,0,0,6],540],[[2,1,1,0,3,0,3],18],[[4,1,1,0,1,0,3],9],[[4,2,0,0,2,2,0],60],[[4,2,0,0,0,0,4],108],[[2,0,0,0,2,2,4],8],[[4,0,0,0,2,2,2],12],[[2,1,1,0,1,2,3],7],[[2,2,0,0,2,2,2],8]];
const mult=new Map(types.map(([t,m])=>[key(t),m]));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
let count=0,dist=Array.from({length:20},()=>Array(20).fill(0));
for(let m=0;m<32768;m++){
 let v=C.map(x=>pc(x&m)%2);
 if(v.reduce((a,b)=>a+b)!==10)continue;
 let k=key(cats.map(c=>c.reduce((s,i)=>s+v[i],0))),w=mult.get(k)||0;
 count+=w;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)dist[i][j]+=w*(v[i]^v[j]);
}
if(count!==41040||dist.some((r,i)=>r.slice(0,i).some(d=>d!==21600)))throw Error("bad");
```

The construction can be appended to *any* valid bank: f(d+21600)<=f(d)+41040. Consequently f(d)=19d/10+O(1). More strongly f(d)-ceil(19d/10) is an integer bounded below, nonincreasing along each of the 21600 residue classes. It eventually stabilizes on each class; thus the exact integer optimum is eventually periodic-affine with increment (21600,41040). For lies t this reads f(2(t+10800)+1)=f(2t+1)+41040 for all sufficiently large t. This is an existence result for an eventual period, not a claim that the transient or fundamental period has been determined. Any exactly uniform balanced block in this language necessarily has distance divisible by40, while the explicit block supplies 21600. The gap between those periods is a concrete finite design problem.

The proof has three separate structural sources: the six-point 3|3 cut clock supplies the distance-sum method; the four-space column/Fourier grammar supplies the integral phase restriction; the actual feasible-word incidence graph supplies the restricted balanced cut orbits. In contrast to an unrestricted coding table this is a construction on exactly the same marked relation frame for every fault height. No infinite prime-renewal claim is made.
