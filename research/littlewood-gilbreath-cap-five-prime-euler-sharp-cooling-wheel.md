# Cap five restores possible Euler coverage but forces cooling by depth 20

At cap four (full gaps at most eight) the [finite wheel obstruction](https://github.com/eliottcassidy2000/math/blob/cb74ea20d63284773170266ae5e3d02e30003ea1/research/littlewood-gilbreath-cap-four-prime-euler-wheel-obstruction.md) rules out a full 32-label tour on any 40 consecutive odd primes. At cap five (full gaps at most ten) the answer separates into two claims:

1. **Unconditional:** every such prime Euler window cools to the binary alphabet by depth 20, counting its initial half-gap row as depth zero. In particular its half-gap apex is 0: the [exact Euler voltage code](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) has even parity. At final index 38, Pascal exponent 38 on the half-gaps gives exponent 39 on the prime bits, reading all eight bits in the first panel and all eight in the final panel; the parity is the weight parity of the voltage mask.
2. **Conditional sharpness:** an admissible forty-site template reaches depth 20. The prime-tuples hypothesis for admissible linear forms implies infinitely many consecutive-prime copies after adjoining composite guards. No actual consecutive-prime occurrence is claimed.

## Exhaustive finite certificate at unbounded heights

Use the wheel 9,699,690 (primes through 19). As for cap four, a gap greater than ten in its allowed residues separates runs and cannot be crossed. There are 1,994 runs long enough to contain forty sites. On each run enumerate subsequences with steps at most ten. As soon as a named Euler label repeats the branch cannot be full. Exact depth counts among the surviving 3,172 wheel subsequences:
`
depth    4   5   6    7     8   10   11   14  20
count   58  50  16  132  1488    8  708  704   8
`
Translations by the wheel modulus do not change any named edge, because all its mod-4 reads are even XORs. The seven starts at odd primes at most 19 have a full gap of 14 in their first 40 primes, so none is a missing small exception.

## Sharp arithmetic template

One of the eight depth-20 templates occurs at the wheel representative 695969, with offsets
`
0, 2, 8, 14, 24, 30, 32, 42, 50, 54, 60, 68, 74, 80, 84, 92, 98, 102, 110, 120, 128, 138, 140, 150, 152, 162, 170, 180, 182, 192, 200, 204, 212, 218, 222, 224, 228, 234, 242, 252
`
This 40-tuple misses at least one residue at all primes through 19 by its wheel representative, and at 23,29,31,37 it uses 22,27,26,29 residues respectively. A prime >40 cannot be covered by forty sites, completing admissibility. To enforce *consecutiveness* conditionally, choose one distinct prime exceeding 252 per unmarked offset in [0,252], and use CRT to make the unmarked affine value divisible by its designated prime. These primes do not divide any difference between the guarded offset and a marked one, so the marked forms in the resulting progression remain admissible. Under the prime-tuples hypothesis infinitely many of their simultaneous prime evaluations survive the composite guards. The template is thus sharp conditionally, not a claim of literal observed prime copies.

### Replay
~~~js
const W=9699690, ps=[3,5,7,11,13,17,19], R=[];for(let i=1;i<W;i+=2)if(ps.every(p=>i%p))R.push(i);
const table=new Uint8Array(512);for(let w=0;w<512;w++){let b=(w^(w>>8))&1;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){b^=((w>>((r+j)&7))&1)<<r;if(!j)break}table[w]=b}
let cut=R.findIndex((v,i)=>v-(i?R[i-1]:R.at(-1)-W)>10), C=[],n=R.length, runs=[];
for(let k=0;k<n;k++){let j=(cut+k)%n,x=R[j]+(cut+k>=n?W:0);if(C.length&&x-C.at(-1)>10){if(C.length>=40)runs.push(C);C=[]}C.push(x)}if(C.length>=40)runs.push(C);
let A=new Int32Array(40), nodes=0, full=0, record=null, depth=0,hot=0,heights={},maxCool=[-1],firstAdm=null,adm=0;
function DFS(B,i,k,w,used){nodes++;if(k>depth)depth=k;if(k===40){full++;let h=Array.from(A).slice(1).map((p,j)=>(p-A[j])/2),t=0;
while(h.some(x=>x>1)&&h.length>1){h=h.slice(1).map((v,j)=>Math.abs(v-h[j]));t++}
if(h.some(x=>x>1))hot++;heights[t]=(heights[t]??0)+1;if(t>maxCool[0])maxCool=[t,Array.from(A)];
if([23,29,31,37].every(p=>new Set(A.map(x=>x%p)).size<p)){adm++;if(!firstAdm)firstAdm=Array.from(A)}
return false;}
for(let j=i+1;j+40-k<=B.length&&(i<0||B[j]-B[i]<=10);j++){const t=(w>>1)|(((B[j]>>1)&1)<<8), edge=1<<table[t];
if(k>=8&&(used&edge))continue;A[k]=B[j];if(DFS(B,j,k+1,t,k>=8?used|edge:0))return true;}return false;}
let scanned=0;for(let B of runs){scanned++;if(DFS(B,-1,0,0,0))break;}
console.log({scanned,nodes,full,depth,hot,heights,maxCool,adm,firstAdm});
~~~
