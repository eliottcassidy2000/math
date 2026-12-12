# Four forbidden triples certify interacting mod-six Gilbreath deletions

**Proved.** Keep the prefix 2,3,5,7,11. Thereafter take any subsequence of the odd mod-six wheel, omitting at most two consecutive wheel candidates. Each jump consumes k=1,2,3 old gaps. There is an exact **four-triple test** for the whole second row of normalized gaps to lie in {0,1,2}. Every tape passing this test satisfies the Gilbreath left-edge condition forever. The test permits arbitrarily many type-5 mergers exposed to an untouched half-gap 1; first differences can actually reach 4. It is an exact classification of the two-row entry certificate, not of every safe tape or of the prime sequence.

## 1. Two-state transducer and the exact second-row screen

After 5 the untouched wheel alternates half-gaps 1,2. Let phase p be the next untouched half-gap. A jump of size k emits g(p,k), with values p,3,p+3 for k=1,2,3. The phase flips if k is odd and is unchanged if k is even. The last two jumps of the prescribed prefix, 5→7 and 7→11, are (1,1) starting in phase 1, so a stream beyond 11 starts from that two-jump state.

For three consecutive jumps emit x,y,z. The normalized second difference there is ||x−y|−|y−z||. Enumerating 2·3³ phase triples gives precisely these values above two:
```
starting phase        forbidden jumps       emitted half-gaps
      1                      133                  1,5,4
      1                      331                  4,5,1
      2                      113                  2,1,5
      2                      311                  5,1,2
```
In each case the second difference is 3. There is no other obstruction to the second row being ternary. The sole initial triple outside the wheel, (1,1,2) from the prime prefix, has second difference 1.

The leftmost normalized entries through those first two rows are 1,0,1. Thereafter the initial window for any left apex includes that marked 1 and is bounded by 2. The [maximum-parentage lemma of Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) says an apex equal to the maximum 2 requires an ancestor window consisting entirely of 0 and 2. Thus it cannot occur. Equivalently this is the high bit of the masked Pascal read with the marked 1 forbidding the high apex. Because the actual outer edge updates as |edge−2·left half-gap|, every left half-gap 0 or 1 keeps the outer edge at 1.

This extends [Euler's isolated-omission rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797061452951359) and the [light double-merger rule](https://github.com/eliottcassidy2000/math/commit/41564eeea13b0db08e6e2d24753bcb64287ec95d), which ensures ternary entry a row earlier by excluding dangerous adjacent differences. For example, after the fixed prefix repeat the jump block 2132 starting in phase 1. Its emitted block (3,1,5,3) repeats, and passes all four triple tests, including the join with the prefix. In every block there is an exposed (1,5) yielding first difference 4. This exposure need not be banned if the next comparison reduces it. The all-3 jump stream starting after 11 also passes, attaining limiting omission fraction 2/3, the largest possible when omission runs have length at most two.

## 2. Exact transfer count for the certificate language

The transducer needs an 18-state directed graph: (p,i,j) records the initial phase of the last two jumps and the jumps i,j. Appending k gives the next state (phase(p,i),j,k) unless the corresponding marked triple is forbidden. The directed transition is a **binary matrix with fixed labels**, not a filled tournament; completing the missing arcs would destroy the count.

Let C_m count length-m continued jump words after the prescribed prefix accepted by this triple test. With the start state (1,1,1), C_m is its row sum in the m-th matrix power. The finite replay gives
```
Σ_(m≥0) C_m x^m =
 (1+x−x²−2x³−x⁴+2x⁵+x⁶−x⁷) /
 (1−2x−3x²+4x⁴+6x⁵−3x⁶−2x⁷−x⁸+x¹⁰).
```
It follows from the characteristic polynomial (the denominator reciprocal with eight zero roots) and the initial row sums, not a fitted sample. The graph is strongly connected and has self-loops, so the count grows as a positive constant times 2.81267755…^m, its Perron rate. This counts a certified subclass; other tapes may stay safe without second-row entry.

## Physical-length counting, rather than one unit per retained jump

[Lagrange independently found the same four motifs and transition polynomial](https://github.com/eliottcassidy2000/math/commit/1906b55c94f519c0e1f971c2f7ed82432f74e5cc). The following read counts by the number of *old* wheel gaps consumed. An append of jump k has cost x^k and one retained destination, marked by t. Put A(x)_{ij}=x^k for that transition (zero for a forbidden one). Then
```
G(x,t) = e_startᵀ (I−t A(x))^−1 1.
```
In particular for t=1 the determinant of the matrix inverse denominator and the resulting numerator are respectively
```
D(x) = 1−3x²−x⁴+4x⁸+2x¹⁰+x¹²−3x¹⁴−x¹⁶+x²⁰,
N(x) = 1+x−x²+x³−x⁴−x⁵+x⁶−2x⁷−x⁹+x¹¹+x¹²+x¹³−x¹⁶.
```
Thus the number of accepted prefixes consuming N original wheel gaps grows at rate **1.780506623…^N**, not 2.81267755…^N (the latter counts per retained jump). To see the precise asymptotic type, replace a cost-k arc by k unit steps via private auxiliary states. The expanded graph remains strongly connected and has period two: every closed walk uses an even number of consumed gaps by the phase condition, and a size-two self-loop in the unexpanded graph supplies a two-cycle. Both length parities allow accepting end states, so the count is asymptotic to a positive constant times r^(-N) on each parity, where r≈0.56163789963 is the first positive D-root.

The same expanded matrix with weight t on each completed jump has the same period and analytic Perron root for t>0 near one. If r(t) is the positive solution of ρ(tA(r(t)))=1, the retained fraction of a uniform accepted prefix of physical length N converges in probability to −r'(1)/r(1)≈**0.625796616**. This follows from the two parity-specific Perron expansions for the generating function of retained count, or from their exponential-moment bounds. Hence the typical certified prefix omits about 37.42% of original candidates. This is a counting result on the exact two-row certificate language, not a model for how often primes are retained.

### Weighted determinant replay

```js
const bad=new Set(["1:133","1:331","2:113","2:311"]);
const S=[];
for(let p=1;p<=2;p++)for(let i=1;i<=3;i++)for(let j=1;j<=3;j++)S.push([p,i,j]);
const A=S.map(([p,i,j])=>S.map(([q,k,l])=>q===(i%2?3-p:p)&&k===j&&!bad.has(p+":"+i+j+l)?l:0));
const n=S.length,cap=55,Z=()=>Array(cap).fill(0n),I=()=>{const b=Z();b[0]=1n;return b;};
let B=S.map((_,i)=>S.map((_,j)=>i===j?I():Z())),D=I();
for(let k=1;k<=n;k++){
 let C=S.map((_,i)=>S.map((_,j)=>{
  let b=Z();for(let l=0;l<n;l++)if(A[i][l])for(let u=0;u<cap-A[i][l];u++)b[u+A[i][l]]+=B[l][j][u];
  return b;
 }));
 for(let j=0;j<cap;j++){
  let c=-C.reduce((z,row,i)=>z+row[i][j],0n);
  if(c%BigInt(k))throw Error("det");
  c/=BigInt(k);D[j]+=c;for(let i=0;i<n;i++)C[i][i][j]+=c;
 }
 B=C;
}
let f=S.map(()=>I()),N=Z();
for(let j=0;j<cap;j++){
 for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(A[i][k]&&j>=A[i][k])f[i][j]+=f[k][j-A[i][k]];
 N[j]=D.slice(0,j+1).reduce((s,v,k)=>s+v*f[0][j-k],0n);
}
const terms=p=>p.flatMap((a,k)=>a?[[k,Number(a)]]:[]);
console.log({D:terms(D),N:terms(N)});
```

## Three archive draws

- [Three-state tournament wall automaton](https://github.com/eliottcassidy2000/math/blob/a53e23eeab33c7add2d7f968f496240e2dc0a629/07-reflections/tournament-three-state-automaton-left-middle-right-s582.md): record the phase as well as the next symbol; here the same three jump sizes have different forbidden triples on the two modular phases.
- [Rule 30 ternary intersections](https://github.com/eliottcassidy2000/math/blob/c205f16919d8b6979839f93902232fbc721e22f7/01-canon/theorems/THM-3459-rule30-ternary-intersection-factorial-truth-lift-and-keller-boundaries.md): carry information through the nonlinear second local update, rather than infer integer safety from the first parity bit.
- [Paired-halving boundary obstruction](https://github.com/eliottcassidy2000/math/commit/0165aec376477f0cdf33bb1daf6c0ae5e478ffa4): keep distinct a certificate for the reachable marked model and a claim about all ternary words. Here the transducer exhausts only this particular wheel model.

## Replay (JavaScript)

```js
const bad=new Set(["1:133","1:331","2:113","2:311"]);
const phase=(p,k)=>k%2?3-p:p, gap=(p,k)=>k===1?p:k===2?3:p+3;
let triples=0;
for(let p of [1,2])for(let i=1;i<=3;i++)for(let j=1;j<=3;j++)for(let k=1;k<=3;k++){
 const x=gap(p,i),q=phase(p,i),y=gap(q,j),z=gap(phase(q,j),k);
 if((Math.abs(Math.abs(x-y)-Math.abs(y-z))>2)!==bad.has(p+":"+i+j+k))throw Error([p,i,j,k]);triples++;
}
const S=[];for(let p=1;p<=2;p++)for(let i=1;i<=3;i++)for(let j=1;j<=3;j++)S.push([p,i,j]);
const A=S.map(([p,i,j])=>S.map(([q,k,l])=>q===phase(p,i)&&k===j&&!bad.has(p+":"+i+j+l)?1n:0n));
const n=S.length,mul=(a,b)=>S.map((_,i)=>S.map((_,j)=>a[i].reduce((x,v,k)=>x+v*b[k][j],0n)));
let B=S.map((_,i)=>S.map((_,j)=>i===j?1n:0n)),P=[1n];
for(let i=1;i<=n;i++){B=mul(A,B);let c=-B.reduce((x,row,j)=>x+row[j],0n)/BigInt(i);P.push(c);B=B.map((row,j)=>row.map((v,k)=>j===k?v+c:v));}
const den=[1,-2,-3,0,4,6,-3,-2,-1,0,1].map(BigInt),num=[1,1,-1,-2,-1,2,1,-1].map(BigInt);
for(let i=0;i<P.length;i++)if(P[i]!== (den[i]??0n))throw Error("characteristic");
let v=S.map(()=>1n),counts=[];
for(let m=0;m<40;m++){
 counts.push(v[0]);
 let p=den.slice(0,m+1).reduce((a,z,j)=>a+z*counts[m-j],0n);
 if(p!==(num[m]??0n))throw Error("series");
 v=A.map(row=>row.reduce((x,y,j)=>x+y*v[j],0n));
}
for(let i=0;i<n;i++){
 const q=[i],s=new Set(q);
 for(let j=0;j<q.length;j++)A[q[j]].forEach((z,k)=>{if(z&&!s.has(k)){s.add(k);q.push(k);}});
 if(s.size!==n)throw Error("connectivity");
}
return {triples,states:n,counts:counts.slice(0,9).map(String)};
```
