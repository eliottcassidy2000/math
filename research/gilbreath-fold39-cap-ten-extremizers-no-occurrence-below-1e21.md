# Cap-ten fold 39: the run of 22 cannot start at a prime up to 10^21

A cap-ten support means every consecutive full prime gap used by the row is at most ten. In any such support the length of a constant-parity fold-39 run whose first supporting prime is at most **10^21** is at most **21**. Here fold 39 acts on half-gaps by absolute differences. In particular 22 zeros cannot occur under the same restrictions. This is a finite actual-prime exclusion, not a bound on the unrestricted first column.

The [uniform 22 bound and exact shape replay](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) reduce the test to the 42 admissible tapes in its `good.yes` array. Each has 62 marked sites, and its full span is 378, 380 or 386. This combines the short-support Pascal catalogue with the CRT half of the earlier [cap-eight exclusion](https://github.com/eliottcassidy2000/math/blob/55761ef6e07c1d0333c3d7059272901347870b44/research/gilbreath-cap8-fold39-billion-spacing-and-1e21-sieve.md).

For each tape, choose all allowed start classes modulo the primorial through 47, including odd parity. Segmented sieving on those disjoint progressions leaves zero admissible pairs of (start, tape) through 10^21 once the primes through 997 have been applied. There were **10,512,513** pairs before the segmented sieve. When the start itself is greater than 997, each marked site eliminated by a sieve prime is genuinely composite. For starts at most 997, the gap 997 to 1009 is an impassable barrier, and the maximum cap-ten component through 997 has only 30 primes, too few. There is therefore no small-prime exception. Every long run has an initial segment of length 22, so only the start of that segment, not the location of its final prime, needs to be bounded.

## What it costs to enforce consecutiveness on paper

This is separate from the finite actual-prime exclusion. In half-coordinates, for each odd prime p the occupied residues of the marked offsets are forbidden hole choices. If exactly one residue is open, it is forced and automatically blocks any unmarked offset in that residue. All forced residues are found through 61: for p>62 the 62 marked sites leave at least two openings. After these free blocks, 6 tapes have four residual unmarked sites and 36 have six.

A paid prime chooses one still-open hole and blocks all residual sites in that one residue. An exact mask dynamic program (one step per prime, skip or choose one hole) gives:

| Half-span | Residual sites | Minimum paid primes | Tapes |
|---:|---:|---:|---:|
|189|4|4|4|
|193|4|4|2|
|190|6|4|22|
|190|6|5|14|

The earliest prime cutoff allowing *any* complete paid guard is as small as 47 (four tapes) and as large as 73 (two tapes). The two all-one folded rows have half-span 193 and each first closes at 71 with four paid primes. For the published example beginning 334353, the remaining offsets are 4,45,174,189; assign open residues 26 mod 37, 4 mod 53, 45 mod 59 and 47 mod 71. No pair of these four offsets has a usable shared open hole.

The finite search for the global minimum guard count is exact: no prime larger than the span covers two distinct offsets. Beyond the span every residual singleton is legal. There are more than six primes in (193,250), enough to replace all larger guards by distinct such primes without affecting the smaller guards. For any successful guard set the CRT simultaneously avoids divisibility at all marked sites and forces the unmarked sites composite for all sufficiently large starts in its progression. The resulting 62 linear forms remain admissible: at a prescribed prime they all avoid zero, and at any other prime the affine progression ranges over all residues, with a missing residue by the tape's initial admissibility. Thus the chosen guard makes these tapes conditionally attainable as consecutive primes under Dickson's conjecture. There is no unconditional infinite realization here.

## Replay

Append to the cited shape replay. The following counts start/tape pairs (not distinct integer starts).

```js
const ps=[];
for(let p=2;p<1000;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const odds=ps.slice(1);
let run=1,maxRun=1,raw=0,left=0;
for(let i=1;i<ps.length;i++){
  run=ps[i]-ps[i-1]<=10?run+1:1;maxRun=Math.max(maxRun,run);
}
if(ps.at(-1)!==997||maxRun!==30||
   !Array.from({length:11},(_,i)=>998+i).every(x=>ps.some(p=>x%p===0))||
   ps.some(p=>p*p<=1009&&1009%p===0))throw Error("small primes");
const table={},cut={};const X=10n**21n;
for(const {word} of good.yes){
  const a=[0];for(const c of word)a.push(a.at(-1)+Number(c));
  const span=a.at(-1), S=new Set(a);
  const hits=p=>{const h=new Set(a.map(x=>x%p));
    return Array.from({length:p},(_,i)=>i).filter(i=>!h.has(i));};
  const forced=odds.filter(p=>p<=61).map(p=>[p,hits(p)]).filter(([,h])=>h.length===1);
  const U=Array.from({length:span},(_,i)=>i).filter(i=>!S.has(i)&&
    !forced.some(([p,h])=>i%p===h[0]));
  const b=1<<U.length; let D=Array(b).fill(Infinity),first=0;D[0]=0;
  for(const p of odds.filter(p=>p<250)){
    const mask=new Set(hits(p).map(h=>U.reduce((v,x,i)=>v|((x%p===h?1:0)<<i),0)));
    const E=D.slice();
    for(let i=0;i<b;i++)for(const m of mask)if(m)E[i|m]=Math.min(E[i|m],D[i]+1);
    D=E;if(!first&&Number.isFinite(D.at(-1)))first=p;
  }
  const k=[span,U.length,D.at(-1)].join(":");
  table[k]=(table[k]??0)+1;cut[first]=(cut[first]??0)+1;
  let M=2n,R=[1n];const tests=[];
  for(const p of odds){
    const B=BigInt(p),bad=new Uint8Array(p);
    for(const x of a)bad[(p-2*x%p)%p]=1; // actual start, full offsets
    if(p<=47){
      const V=[],d=Number(M%B);
      for(const r of R){let h=Number(r%B);
        for(let j=0;j<p;j++,h=(h+d)%p)if(!bad[h])V.push(r+BigInt(j)*M);}
      R=V;M*=B;
    }else tests.push([p,B,bad]);
  }
  for(const r of R){
    if(r>X)continue;
    const N=Number((X-r)/M), mark=new Uint8Array(N+1);raw+=N+1;
    for(const [p,B,bad] of tests){
      const h=Number(r%B),d=Number(M%B);let inv=1;
      while(inv*d%p!==1)inv++;
      for(let z=0;z<p;z++)if(bad[z])
        for(let t=(z-h+p)*inv%p;t<=N;t+=p)mark[t]=1;
    }
    left+=mark.reduce((v,u)=>v+(u===0?1:0),0);
  }
}
if(raw!==10512513||left!==0||table["189:4:4"]!==4||table["193:4:4"]!==2||
   table["190:6:4"]!==22||table["190:6:5"]!==14||
   cut[47]!==4||cut[73]!==2)throw Error("guard or sieve census");
```
