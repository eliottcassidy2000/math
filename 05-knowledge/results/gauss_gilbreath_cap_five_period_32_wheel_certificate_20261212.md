# Gilbreath half-gaps ≤5: binary contraction after the pentagon gate

**Finite exact theorem for actual primes, and more generally for a modular surrogate.** Suppose a block of increasing odd integers larger than 19 lies in the reduced residue classes of the odd-prime wheel through 19. If every consecutive half-gap in the block is at most 5, every apex of depth at least 46, counting the half-gap row as depth zero, is in {0,1}. It suffices that the input numbers be actual primes greater than 19. The argument is not a bound for blocks containing larger gaps.

This closes the height-2 question in [Euler's cap-five pentagon result](https://app.slack.com/archives/C0CR5PHT4LR/p1797061899948929). It uses the depth-32 cap from the wheel through 17; it does not need the concurrently announced CRT sharpening to depth 31. [Euler's cap-four follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1797062041714499) obtains the sharp depth 4 for smaller inputs; that argument does not cover cap five.

## The first gate: the 5-cycle

For a nonnegative row let D take adjacent absolute differences. At any fixed global cap M, a descendant equal to M has parents 0 and M. Inductively, its entire ancestor segment at an earlier row lies in {0,M}: both parents are extremes; among their ancestors every child equal to M forces extreme parents and every adjacent child equal to 0 forces equal parents, propagating the extremal condition across that ancestral segment.

Write odd integers as 2x+1. Consecutive steps 1,1 or 5,5 in x are impossible modulo 3: either pair visits all three residues, one forbidden. At depth one, maximum 4 is attained only at 1 next to 5. A depth-two value 4 would require an adjacent 0 and 4 in depth one, therefore a repetition of either 1 or 5 around that comparison. The depth-two cap is 3.

If a depth-32 apex is 3, its depth-two ancestor row is in {0,3}, with a 3 present. The depth-one row consists either of values in {0,3} or of values in {1,4}, by propagation modulo 3 and the depth-one cap 4. In the first case the raw gaps lie in one residue class modulo 3. Class 0 forces all gaps 3, while classes 1 or 2 force two same nonzero steps modulo 3, both impossible for this cone. In the second case the raw gaps move on a pentagon: two consecutive gaps in {1,2,3,4,5} differ by 1 or 4.

The finite longest pentagon word on the wheel through 17 is 32 gaps, verified by the first DP in the replay. The state records the current wheel coordinate and the last gap. Cut the wheel at a run of at least five forbidden coordinate sites so all allowed steps increase in an unwrapped ordering. Inductively the longest word ending at (x,d) has length 1+max of the state at (x−d,e) over e with |d−e|∈{1,4}; an empty maximum counts as zero. A depth-32 apex has 33 raw gaps and cannot be 3. Thus its row has cap 2.

## The second gate: period 32 is necessary, not sufficient

If a later apex is 2, the extremal ancestor lemma requires every entry in its depth-32 input segment to be even. Over F₂, D^32=1+S^32, where S shifts one coordinate, so the raw gap parity word must repeat at lag 32. No parity information is used to claim this alone rules out an apex of 2.

Cut the wheel through 19 at every gap above 5. A cap-five subsequence cannot cross any of these barriers, so each possible input sits entirely inside one component. The replay coalesces components with equal translated or reflected gap lists, which is exact: absolute differences commute with reversal. Enumerate all jumps of length at most 5 inside each representative component, maintaining the lag-32 condition as soon as a raw gap can be compared to its partner. On reaching 47 gaps, evaluate the **integer** apex. The branch can also be stopped if fewer than the necessary number of candidate vertices remain; this uses only the fact that each step visits a new vertex.

For length 47 there are 286 relevant component shapes. The replay visits 124,935,154 partial paths and retains 335,981 complete paths of the requisite parity. Every one has apex 0. The depth-32 cap and the parity necessity therefore rule out apex 2 at depth 46. Since absolute differences preserve the binary alphabet, applying this to all length-47 subwindows proves the conclusion at every later depth. The wheel permits much longer small-gap words, up to 83 gaps, so this is not just the absence of sufficiently long capped paths. Nor is the parity test alone decisive, as thousands of parity-admissible cones survive the gate.

A real lower witness is the consecutive-prime block from 4201 through 4289, with 14 half-gaps (5,3,1,5,1,5,1,5,3,1,5,1,5,3). Its depth-13 apex is 2. The replay verifies primality and consecutiveness directly. The cutoff 46 here is an upper bound, not a claim of sharpness. Large-gap cones and a global prime-specific left-edge certificate remain open.

## Exact replay (JavaScript)

```js

function pentagon(ps){
 const W=ps.reduce((a,p)=>a*p,1),ok=new Uint8Array(W).fill(1);
 for(const p of ps)for(let x=(p-1)/2;x<W;x+=p)ok[x]=0;
 let pivot=-1;
 for(let x=0;x<W;x++)if(ok[x]&&[1,2,3,4,5].every(d=>!ok[(x+d)%W])){pivot=x;break;}
 if(pivot<0)throw Error("no wheel cut");
 let masks=new Uint8Array(W*6),M=0;
 for(let j=1;j<=W;j++){let x=(pivot+j)%W;if(!ok[x])continue;
  for(let d=1;d<=Math.min(5,j-1);d++)if(ok[(x+W-d)%W]){
   let v=1;for(let e=1;e<=5;e++)if(Math.abs(d-e)===1||Math.abs(d-e)===4)v=Math.max(v,1+masks[6*(j-1-d)+e]);
   masks[6*(j-1)+d]=v;M=Math.max(M,v);
  }
 }return M;
}

undefined
if(pentagon([3,5,7,11,13,17])!==32)throw Error("height three");
if(rows.length!==153560||buckets.size!==20173||Math.max(...buckets.values().map(r=>r.length))!==84)throw Error("wheel");
const z=cert(47);
if(z.C!==286||z.count!==124935154||z.complete!==335981||z.ones!==0||z.non!==0)throw Error("certificate");
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2;};
const l=[];for(let x=4201;x<=4289;x++)if(prime(x))l.push(x);
const v=l.slice(1).map((x,i)=>(x-l[i])/2);
if(v.join(",")!=="5,3,1,5,1,5,1,5,3,1,5,1,5,3")throw Error("prime control");
for(let t=v.length-1;t>0;t--)for(let i=0;i<t;i++)v[i]=Math.abs(v[i+1]-v[i]);
if(v[0]!==2)throw Error("witness");
console.log(z);
```
