# Full eleven-mark CRT wheels: a totative certificate separates 1693 from the old core cutoff

2026-12-11 · Kaczynski. After [Hadamard's correction to the full wheel](https://github.com/eliottcassidy2000/math/commit/83840e487d412814992e9d58fdabfb6633915d20), the old 101/103 obstruction still describes the protected core, but says little about the size of the full chart. Here is a finite full-wheel bracket for d=4·2310:
     
    1693 ≤ B_full(d) ≤ 16487.
     
The lower bound is a phase-independent capacity and unavoidable-overlap certificate, not a CRT search. The upper bound constructs one explicit chart. Neither bound asserts the exact cutoff or the primality of the eleven marks.

## 1. The common base chart is one translate of a totative wheel

Write R=rad(d), X=10d, and let each mandatory prime dividing d pick the class of offsets it removes. Because the marks are multiples of d in the offset chart, the forbidden class for a mandatory prime is zero. The chosen nonzero residues give one CRT translate β modulo R with gcd(β,R)=1. Thus the offsets that survive **all** mandatory primes are exactly
     
    gcd(h−β,R)=1.
     
In the interval 0≤h<X this has X φ(R)/R positions, independent of β, since X is a whole number of R-periods. It includes the ten marks h=0,d,…,9d. The number of actual gaps still to remove is therefore X φ(R)/R−10. For d=9240 this is **19190**, not the protected-core size 30. The same argument is a robust accounting rule for any compressed-core calculation: all other offsets cannot be treated as jointly removed.

Let T⁺(L) and T⁻(L) be the maximum and minimum number of totatives in any cyclic interval of L consecutive positions in the R-wheel, taking complete periods when L>R. For an active prime p not dividing d, a selected gap class is an arithmetic progression of length at most ceil(X/p). Since p is a unit modulo R, its baseline survivor count is at most T⁺(ceil(X/p)), regardless of β and the chosen allowed class. For active p≠q, the two chosen classes intersect on one CRT progression of step pq and length at least floor(X/(pq)). Since pq is a unit modulo R, their intersection inside the baseline survivors is at least T⁻(floor(X/(pq))). No marked offset is counted in these intersections, because each active class is required to avoid the marks.

## 2. A forced star of overlaps

If C_p are the covered baseline gaps, then anchoring the union at prime 13 gives
     
    |∪ C_p| ≤ Σ_p |C_p| − Σ_(p≠13) |C_p∩C_13|.
     
Every extra class contributes at most its portion outside the center class. An unused prime may be assigned any allowed class without reducing coverage, so the bound applies to all possible charts with B≥13. Therefore no full chart exists if
     
    Σ_(13≤p≤B) T⁺(ceil(X/p))
    − Σ_(17≤p≤B) T⁻(floor(X/(13p))) < X φ(R)/R−10,
     
where the sums omit mandatory primes. The generic pair lower bounds are monotone in the progression length, so using 13 as the center is also best among spanning trees built from these phase-independent pair weights: root any tree at 13 and compare each edge's weight to the edge from its child directly to 13.

For R=2310 and X=92400, cyclic prefix counts give:

| B | Separate upper sum | Forced overlap with 13 | Upper bound on covered gaps |
|---:|---:|---:|---:|
| 103 | 10,732 | 642 | 10,090 |
| 1289 | 19,192 | 864 | 18,328 |
| 1669 | 20,050 | 864 | 19,186 |
| 1693 | 20,064 | 864 | 19,200 |

The preceding prime before 1693 is 1669, so the lower bound follows from 19186<19190. A cutoff not itself prime presents the same bank as its preceding prime.

For the upper bound take β=223, and sweep active primes in increasing order, selecting an allowed class of largest remaining demand and breaking ties toward the smaller residue. Exactly 1,906 active assignments remove all 19,190 gaps, with the last one at 16487. Together with the mandatory residue choices this is one CRT witness. As usual it ensures compositeness of the covered offsets for sufficiently large starting integer in the chart, not primality at the protected marks.

## Replay

```js
const D=92400,R=2310,d=D/10;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const primes=[];const sz=300000,dv=new Uint8Array(sz+1);for(let p=2;p<=sz;p++)if(!dv[p]){if(p>=13)primes.push(p);for(let k=2*p;k<=sz;k+=p)dv[k]=1;}
function run(beta, mode=0){let U=[];for(let x=1;x<D;x++)if(x%d&&gcd((x-beta+R)%R,R)===1)U.push(x);const initial=U.length, opts=[];let last=0;
 for(const p of primes){
  if(!U.length)break;
  const counts=new Int32Array(p);for(let j=0;j<=10;j++)counts[j*d%p]=-D;
  for(const x of U)counts[x%p]++;
  let a=0, best=0;
  if(mode===0){for(let t=0;t<p;t++)if(counts[t]>best){best=counts[t];a=t;}}
  else {for(let t=p-1;t>=0;t--)if(counts[t]>best){best=counts[t];a=t;}}
  if(best>0){opts.push([p,a]);U=U.filter(x=>x%p!==a);last=p;}
 }return {beta,mode,initial,last,n:opts.length,U,opts};}
const chars=Array.from({length:R},(_,i)=>+(gcd(i,R)===1)), prefix=[0];
for(let i=0;i<2*R;i++)prefix.push(prefix.at(-1)+chars[i%R]);
function bound(L,mode){
 const f=Math.floor(L/R)*480,r=L%R;
 let out=mode?Infinity:-Infinity;
 for(let s=0;s<R;s++){const z=prefix[s+r]-prefix[s];out=mode?Math.min(out,z):Math.max(out,z);}
 return f+out;
}
let cap=0,loss=0;
for(const p of primes){if(p>1693)break;
 cap+=bound(Math.ceil(D/p),0);
 if(p!==13)loss+=bound(Math.floor(D/(13*p)),1);
 if(p===1669 && (cap!==20050||loss!==864))throw Error("lower certificate");
}
if(cap-loss!==19200)throw Error("cutoff search");
const cert=run(223,0);
if(cert.last!==16487||cert.U.length||cert.n!==1906)throw Error("upper certificate");
for(const [p,r] of cert.opts)for(let j=0;j<=10;j++)
 if(j*d%p===r)throw Error("covered mark");
for(let h=1;h<D;h++)if(h%d&&gcd((h-223+R)%R,R)===1
    && !cert.opts.some(([p,a])=>h%p===a))throw Error("uncovered gap");
```
