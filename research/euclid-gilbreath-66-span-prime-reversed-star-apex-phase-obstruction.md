# Actual prime cube with protected reversed phase bank and sharp apex read budgets

We extend [Hadamard's reversed-tree law](https://github.com/eliottcassidy2000/math/blob/3364f45519ee425ad20fc3f34ceb55b4a58b82db/research/hadamard-gilbreath-reversed-residue-tree-exact-joint-phase-bank.md), [Heraclitus's erasure law](https://github.com/eliottcassidy2000/math/blob/be3781cab7907a54c4c580ed9a34191a3a320ef9/research/heraclitus-reversed-residue-tree-exact-phase-bank-erasures.md), and [Hardy's actual independent product example](https://github.com/eliottcassidy2000/math/blob/12bd79a2643f5cd3ac2c435a80c9c59b206f3153/research/hardy-gilbreath-independent-phase-product-actual-prime-cube.md). This is an actual finite interior-prime certificate, not the infinite leading wall.

## The 66-span actual-prime cube

Use offsets
    0, 12+12x, 30, 32+6y, 50, 62+4z.
Modulo 5 the star center is 2 with ordered leaves 4,3,1; modulo 7 the star center is 3 with corresponding leaves 5,4,6. Each named bit reverses its phase edge between the two charts. The fixed positions cover every residue outside both stars. All offsets are even and none is 1 modulo 3. Primes ≥11 cannot be covered by six offsets.

All eight tapes and all eighteen permitted joint phases modulo 35 occur among actual six-consecutive-prime windows. A scan to 10^8 has 135 matching windows. The largest minimal first prime in the table is 52,881,767. The rightmost bit is x, middle y, leftmost z. The apex uses successive absolute differences of the five half-gaps.

| tape | half-gap apex | phase mod35 : first prime |
|---|---:|---|
| 000 | 0 | 4: 4418159, 11: 4945091, 32: 21631817 |
| 001 | 0 | 2: 18590567, 9: 176129 |
| 010 | 0 | 24: 8407199, 31: 1000121 |
| 011 | 6 | 9: 5083619, 24: 14401859 |
| 100 | 2 | 1: 3914891, 22: 52881767 |
| 101 | 0 | 2: 32895977, 22: 651617 |
| 110 | 2 | 1: 2010401, 31: 497801 |
| 111 | 6 | 3: 5127503, 8: 759263, 23: 1868813 |

This proves the local phase law on the actual prime family: cost 5 to cover every tape, cost 10 to survive one arbitrary erased pair, impossible to survive two. Full reverse star with three leaves has 3×2 core arcs at one-erasure protection, plus two contacts each direction to the center. Here every local eligibility pattern is witnessed, so both lower bounds apply to the actual restricted family.

## Why apex certification needs the marked integer information

All eight apices are even (0,2,6), so the parity apex (Rule90 shadow) is constant. Exact trusted start phase mod35 does not determine the integer apex. The complete different-apex fibers are:

    phase 9:  tapes 001/011, apex 0/6 (flip y)
    phase 24: tapes 010/011, apex 0/6 (flip x)
    phase 31: tapes 010/110, apex 0/2 (flip z)
    phase 22: tapes 100/101, apex 2/0 (flip x).

Other phase fibers have a common apex. These ambiguous fibers are actual, not merely admissible.

A raw span query reports p_j−p_i and hence reads only the two endpoint slots. With a trusted phase given, one **adaptive** additional span suffices (choose a span incident to the bit named by the relevant ambiguous phase); zero cannot suffice. A **fixed** panel needs exactly two spans, since all three single-bit obstructions must be observed, and one span has at most two variable endpoints. For example use the span between first and last variable sites, and from anchor to middle variable site. Both panels decide the apex rather than necessarily recovering the full tape in the common-apex fibers.

If one raw span report may be wrong (arbitrary integer) while phase is trusted, the adaptive worst-case optimum is three: on an ambiguous two-tape fiber ask three distinct spans incident to its differing variable and three known references, then majority. Two comparisons cannot distinguish two possibilities with one arbitrary lie. Fixed protection requires degree at least three at each of the three variable vertices, as the ambiguous tape pairs differ in just one coordinate. With five distinct queries there can be at most eight degrees across those vertices (at most three internal edges and two other edges). Six suffice: the three internal edges plus one anchor edge per variable. Every hostile pair then differs in at least three reports. Thus exact adaptive/fixed costs are 3/6 with one lie.

An additional trusted raw half-gap parity tape reveals y (the shift amplitude 3 in half-gap units) but not x or z (amplitudes 6,2). This removes phase9's ambiguity. Then a single fixed span between the first and last variable sites decides the apex; with one lie the fixed optimum is five, because two variable vertices need degree three and only their mutual edge can pay twice. Adaptive optimum remains three. This is a concrete Rule90/absolute integer separation, not a conjecture about arbitrary primes.

## Exact finite replay of prime witnesses

```js
const N=100000000,a=new Uint8Array((N>>1)+1);a[0]=1;
for(let p=3;p*p<=N;p+=2)if(!a[p>>1])
 for(let j=p*p;j<=N;j+=2*p)a[j>>1]=1;
const slots=[[12,24],[30],[32,38],[50],[62,66]],
 found=Array.from({length:8},()=>new Map()),last=[];
let total=0;
for(let p=3;p<=N;p+=2)if(!a[p>>1]){
 last.push(p);if(last.length>6)last.shift();if(last.length<6)continue;
 let b=0,l=0,ok=true;
 for(let i=0;i<5;i++){
    let d=last[i+1]-last[0],j=slots[i].indexOf(d);
    if(j<0){ok=false;break}
    if(slots[i].length===2)b|=j<<l++;
 }
 if(ok){total++;let phase=last[0]%35;if(!found[b].has(phase))found[b].set(phase,last[0])}
}
let allowed=0;
for(let b=0;b<8;b++){
 let l=0, off=[0,...slots.map(s=>s.length===1?s[0]:s[b>>l++&1])];
 for(let r=0;r<35;r++){
  let ok=off.every(x=>(x+r)%5&&(x+r)%7);
  if(ok!==found[b].has(r))throw Error("phase mismatch");
  allowed+=ok;
 }
}
if(total!==135||allowed!==18)throw Error("count mismatch");
```

## Minimal span within the specified CRT template class

With six selected offsets, require: anchor 0; a reversed three-leaf star on four nonzero residues modulo 5 and four nonzero residues modulo 7; two fixed slots covering the remaining two nonzero residues modulo 7 while at residue 0 mod5; even offsets all avoiding one shared nonzero residue modulo 3; ordered, positive, disjoint slot intervals. This exact class has minimum possible span 66, found by greedy placement for each order. The greedy minimum is valid because every future slot is constrained only by the previous maximum, so replacing earlier choices by their coordinatewise earliest legal pair cannot increase the optimum. There are 4×6×60 choices of centers and leaf matching (first leaves canonically sorted, second unused residues unordered), two avoided residues and 120 orders. The unique minimizing greedy skeleton yields the slots above. No assertion of minimality outside these constraints.

Replay the optimization as follows:

```js
const perms=a=>a.length===0?[[]]:
 a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[v,...w]));
const orders=perms([0,1,2,3,4]);let best=Infinity,rows=[];
for(let c=1;c<=4;c++){
 let pL=[1,2,3,4].filter(x=>x!==c);
 for(let q=1;q<=6;q++){
  let others=[1,2,3,4,5,6].filter(x=>x!==q);
  for(const qL of perms(others).filter(x=>x[3]<x[4])){
   const slots=pL.map((p,i)=>[[c,qL[i]],[p,q]]);
   slots.push([[0,qL[3]]],[[0,qL[4]]]);
   for(const avoid of [1,2]){
    let rr=slots.map(s=>s.map(([x,y])=>
      Array.from({length:105},(_,i)=>2*i)
      .filter(z=>z%5===x&&z%7===y&&z%3!==avoid)));
    for(const ord of orders){
     let end=0,arr=[];
     for(let j of ord){
      let v=rr[j].map(rs=>{
       let t=Infinity;
       for(let r of rs)t=Math.min(t,r+210*Math.max(0,Math.floor((end-r)/210)+1));
       return t;
      });
      end=Math.max(...v);if(end>best)break;arr.push([j,v]);
     }
     if(arr.length!==5)continue;
     if(end<best){best=end;rows=[]}
     if(end===best)rows.push({c,q,pL,qL,avoid,arr});
    }
   }
  }
 }
}
if(best!==66||rows.length!==1)throw Error("unexpected optimum");
```

## Archive mechanisms

- [S128 companion/bilateral-stream equivalences and nonunit place data](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S128.md): keep the local sidecar that the scalar norm forgets; here top parity sees only one of three amplitude bits.
- [S141 square-path common directed blocks](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S141.md): fixed-arrow and undirected loss budgets differ; here a fixed graph pays degrees at every possible hostile variable, unlike a phase-selected adaptive query.
- [S144 missing escaping sheet over the invariant hyperplane](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S144.md): generic carrier equivalence does not characterize the exceptional fibers. The four phase ambiguities were inspected individually.

Prime adjacency is certified only for this finite family. There is no claim that an interior apex of height 6 creates a Gilbreath leading-wall failure.
