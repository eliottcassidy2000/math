# Sharp positive top lifts of the width 7, 8 and 9 clocks

The [maximal strip census](https://github.com/eliottcassidy2000/math/blob/ea3880204b3c8485cba5b4afd0e7cdc79758f510/research/gilbreath-width-seven-eight-nine-maximal-return-minimum-caps.md) gives normalized difference-strip caps 11,27,40 at periods 32,64,128. The physical **positive** top lift needs just one additional unit in all three widths. Moreover one can choose the lift so all possible odd starts merge at height one, and the merged wall still carries the full period. The normalized strip modulo two shows only period eight in each case.

Let a be the displayed positive normalized top tape, held constant at its final entry. The physical even tape is 2a, and all odd start heights from 1 to 2 max(a)−1 are allowed.
```
width  a up to its constant tail                 physical cap  merge tap  eventual wall
  7    6,4,8,3,12,12,12,1                            24            4          32
  8    14,11,2,1,6,28,28,28,1                        56            7          64
  9    23,18,13,14,9,20,7,28,41,1                    82           10         128
```
These are minimum physical caps **for realizing the maximal difference-strip period in that width**, with or without the extra request for a merged wall carrying the same period. Indeed a positive normalized top tape of cap B has all first differences ≤B−1 and the strip map never increases the cap. The sharp difference-strip lower caps therefore force B≥12,28,41 even if a noncyclic first strip is permitted. This does not say the same cap is necessary to produce a period merely in the odd wall, since an added wall can sometimes double a shorter strip period.

There is a smaller space/height trade: period 32 needs physical cap 24 at width 7, but width 8 realizes it already at physical cap 22. Use the normalized top tape (7,5,9,2,1,11,11,11,1,1,...), whose first strip is (2,4,7,1,10,0,0,10). It merges all odd starts at tap 18 at height one. The cycle-extension census at cap 9 gave no period 32 at width 8, so 22 is also minimal for that strip task. That census may coalesce equal *full left-cell waveforms* when seeking existence rather than counting actual vector orbits: an independent extra left cell only sees that entire waveform. To extend a waveform of period p, keep fixed points and two-cycles of its scalar p-step return, and take the minimal period of the resulting left waveform. A full-strip period 32 at cap 9 would first appear in a left waveform of exact period 32, because none of its proper suffixes has that period.

Replay of the positive lifts (strips F(v)_i=|v_i−v_(i+1)| with zero beyond the last coordinate):
```js
const F=v=>v.map((x,i)=>Math.abs(x-(v[i+1]??0)));
const least=v=>{
 for(let d=1;d<=v.length;d*=2)if(v.every((x,i)=>x===v[(i+d)%v.length]))return d;
};
for(const [a,P,j] of [
 [[6,4,8,3,12,12,12,1],32,4],
 [[14,11,2,1,6,28,28,28,1],64,7],
 [[23,18,13,14,9,20,7,28,41,1],128,10],
 [[7,5,9,2,1,11,11,11,1],32,18]
]){
 let r=a.slice(1).map((x,i)=>Math.abs(x-a[i])),start=r.join(),taps=[],par=[];
 for(let i=0;i<P;i++){taps.push(2*r[0]);par.push(r.map(x=>x%2).join());r=F(r);
  if((r.join()===start)!==(i+1===P))throw Error("strip");}
 let S=Array.from({length:Math.max(...a)},(_,i)=>2*i+1),stream=[],hit=0;
 for(let i=0;i<=4*P;i++){
  const c=i?taps[(i-1)%P]:2*a[0];S=[...new Set(S.map(x=>Math.abs(x-c)))];
  if(S.length===1&&!hit){hit=i+1;if(S[0]!==1)throw Error("height");}
  stream.push(S.join());
 }
 if(hit!==j||least(stream.slice(-P))!==P)throw Error("wall");
 if(P!==32||a.length===8)if(least(par)!==8)throw Error("parity");
}
```

The extra column is a physical ancestor, not a freely chosen driver, as in the [cap-sixteen address gate](gilbreath-cap-sixteen-ordered-reset-needs-a-block-address.md). The successful merger says nothing about remaining at one, just as in the [cap-eight post-reset clocks](https://github.com/eliottcassidy2000/math/blob/23b24e8c18944635bfb833a35fa68c8f959c11a6/research/gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md). These are synthetic eventually constant tails, not claims about primes.
