# A 30-residue source bank corrects one error; at least 27 are necessary

The [optimal depth-109 bank](https://github.com/eliottcassidy2000/math/blob/30a89cd0eb4b168e39f579592ca3a71491a8696a/research/gilbreath-cap-twelve-five-error-optimal-puncture.md) protects against errors in computed row cells. The source problem is different: normalize each of the 32 extremal shapes by its first prime and read the marked residues directly. For the 32 binary source tapes $(w_i/2)\bmod2$ there is a bank of **30 named reads** correcting one arbitrary source-bit error; every such bank needs **at least 27**. Optimality of the 30 bank is not asserted. This uses a reference (the first prime modulo four) known independently; it does not account for noise in the reference itself.

The four distance-three pairs force two disjoint triples, at positions (30,31,32) and (132,133,134). Seven other pair-difference supports are mutually disjoint and avoid the six forced taps. Each needs three observations in its own support. These are directly checkable certificates for the lower bound $6+7\cdot3=27$. The upper bank is certified by checking all 496 pairs. It decodes the shape and hence all its subsequent noiseless binary rows. It cannot correct two source errors, even reading the entire source tape.

## Replay

Take the [complete wheel enumeration through 163](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), with A its final map of normalized prime offsets. Append:

~~~js
const S=[...A.values()].map(w=>w.map(x=>x>>1&1)), diffs=new Set();
const bank=new Set([132,133,134,30,31,32,78,104,86,95,65,125,49,69,23,148,57,116,158,149,17,16,107,8,6,141,50,11,153,156]);
let min=Infinity;
for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
 const a=S[i].map((x,k)=>x!==S[j][k]?k:-1).filter(k=>k>=0);
 diffs.add(a.join());
 min=Math.min(min,a.filter(x=>bank.has(x)).length);
}
const forced=[30,31,32,132,133,134];
const lower=[[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]];
const f1=forced.slice(0,3), f2=forced.slice(3);
if(S.length!==32||bank.size!==30||min!==3||
   ![f1,f2,...lower].every(d=>diffs.has(d.join()))||
   new Set([...forced,...lower.flat()]).size!==6+lower.flat().length)
 throw Error("bank or lower certificate");
~~~

Neither bank size applies to arbitrary prime windows; this is a coding problem on the certified finite template family. In particular the larger row-cell error budget is not a source error budget.
