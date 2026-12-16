# A new sharp shift-15 CRT core with exactly four completions

For the nine-gap shift-15 screen, the [sharp common divisor cap is 109](https://github.com/eliottcassidy2000/math/blob/53ca0cd1391ee58ac6487dc68dc09a1871841d2f/research/gilbreath-shift-fifteen-nine-gap-sharp-109-fractional-89.md). Freeze the following new core of residue assignments through prime 79, given as residues of **half-offsets** covered by each prime:
```
1 1 3 2 9 8 12 7 2 13 21 37 20 18 52 39 23 47 33 62 4
```
The half-offsets left uncovered are 5, 14, 27, 29, 72, 102, 117, 120, 128, 138, 153. The primes 83, 89, 97, 101, 103, 107 and 109 each cover at most two. Exhaustive completion of this one core gives exactly four CRT start classes:

| Residues at 83,89,107 | Least positive start residue |
|---|---:|
| 37, 64, 72 | 276717310961387024036924669692583592489540343 |
| 37, 72, 46 | 115744111070402560080508270757486291531965543 |
| 70, 31, 72 | 180114633706432652547716264530048736325885553 |
| 70, 72, 13 | 105444218720505187697860336410884988326952133 |

The assignments at 97, 101, 103, 109 are fixed at 5, 27, 14, 29. The common modulus is 279734996817854936178276161872067809674997230. This is a support calculation for one new core, not a claim that these are all sharp classes or that any of them has ten prime endpoints. Unlike a single independent two-way swap, changing 83 can alter the menu at both 89 and 107.

There is a short structural reason for the four. Seven remaining primes covering eleven sites need at least four two-site buckets. The entire legal menu has only four: 97 covers {5,102}, 101 covers {27,128}, 103 covers {14,117}, and 109 covers {29,138}. They are disjoint and therefore all forced. On the remaining sites {72,120,153}, the 83 bucket cannot cover 72, while the 89 and 107 buckets can cover any singleton. There are exactly 2×2 perfect matchings in that last three-by-three bipartite graph. The joint effect is thus a small matching constraint, not a coincidence of CRT residues.

```js
const E=[0,15,32,54,77,92,125,140,155,170],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109],core=[1,1,3,2,9,8,12,7,2,13,21,37,20,18,52,39,23,47,33,62,4];
const F=P.slice(core.length),X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x)&&!core.some((r,j)=>x%P[j]===r));
if(X.join()!=="5,14,27,29,72,102,117,120,128,138,153")throw Error("core");
const B=F.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>x%p!==r)).map(r=>({r,b:X.reduce((s,x,i)=>s|(x%p===r?1<<i:0),0)})));
const pc=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
if(B.some(b=>b.some(o=>pc(o.b)>2)))throw Error("stock");
const lim=(1<<X.length)-1,Q=[];
function go(i,m,A){
 if(i===F.length){if(m===lim)Q.push(A);return;}
 if(X.length-pc(m)>2*(F.length-i))return;
 for(const o of B[i])go(i+1,m|o.b,[...A,o.r]);
}
go(0,0,[]);
if(JSON.stringify(Q)!=="[[37,64,5,27,14,72,29],[37,72,5,27,14,46,29],[70,31,5,27,14,72,29],[70,72,5,27,14,13,29]]")throw Error("completions");
function crt(R){let s=1n,M=2n;for(let j=0;j<P.length;j++){
 const p=BigInt(P[j]),r=BigInt(R[j]);let k=0n;while((s+M*k+2n*r)%p)k++;s+=M*k;M*=p;
}return String(s);}
if(Q.map(a=>crt([...core,...a])).join()!=="276717310961387024036924669692583592489540343,115744111070402560080508270757486291531965543,180114633706432652547716264530048736325885553,105444218720505187697860336410884988326952133")throw Error("CRT");

```

## Prime search in six classes

The four new classes and two published classes were each screened at indices (0\le k<10^9), using a segmented endpoint sieve through 150,000 and GMP's probable-primality tests to reject remaining composites. There was no ten-endpoint survivor; exactly six starts passed the first seven probable-primality tests, and none passed the eighth. The computation does not rule out starts beyond this range or in other classes.

| Start residue | Sieve survivors | First six tests | First seven tests |
|---|---:|---:|---:|
| 12724429213776792441006990903968853504497989 | 115495 | 1 | 0 |
| 20340123654558979846650894076738519887565453 | 115971 | 4 | 1 |
| 105444218720505187697860336410884988326952133 | 115818 | 5 | 1 |
| 115744111070402560080508270757486291531965543 | 116067 | 6 | 1 |
| 180114633706432652547716264530048736325885553 | 115602 | 7 | 3 |
| 276717310961387024036924669692583592489540343 | 115769 | 2 | 0 |

[Native replay](https://github.com/eliottcassidy2000/math/blob/ee3ffb28c22ff47fce361cab9e56bafae97410b5/research/code/gilbreath-nine-shift15-six-class-scan.cpp); compile with `g++ -O3 -fopenmp … -lgmpxx -lgmp`.
