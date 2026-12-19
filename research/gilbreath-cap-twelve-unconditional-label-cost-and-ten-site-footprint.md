# Ten raw coordinates, and eleven total inputs for a five-bit parity label

[Euler proved that a five-bit linear label needs a three-input check and that total fan-in eleven is optimal under that cap](https://github.com/eliottcassidy2000/math/blob/3a45a5e7a45805a6f4aa94ba60cdf7dc10387807/research/euler-cap-twelve-five-bit-label-minimum-fanin-at-cap-three.md). Here **eleven is the unconditional optimum total**: a four-or-more-input check cannot lower it. In contrast, **ten distinct raw coordinates** are necessary and sufficient to distinguish the same 32 shapes (even with unknown starting phase), if the output may be any function of those coordinates and no error is allowed. Total parity input counts and distinct-coordinate footprints are different optimization problems.

## Why ten raw coordinates

Nine mutually disjoint pair-difference supports force at least one coordinate in each:

    [[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]]

If there are just nine reads there is exactly one chosen site in each support and none outside. Apply these four additional actual pair-difference supports in order:

    [[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,67,68],[69,70,72,73,75,77,78,80,81,83,85,86,87,89,92,94,96],[57,58,60,62,65,95,96],[35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96]]

The first forces the choice in group 4 (zero-based) not to be 69. The second then restricts the choice of group 5 to {70,73,78,81,86,87}, excluding 95. The third forces group 4's choice into {57,60,62,65}. None of these still-eligible choices meets the fourth requirement. Thus nine cannot separate. The ten-coordinate bank

    57, 30, 132, 6, 152, 139, 15, 107, 69, 95

has restricted distance at least one and at most nine for each pair of normalized shapes. Complementing one increases the raw phase-augmented pair's separation to ten minus that distance. Complementing the same shape changes all ten bits. This proves separation also without the reference bit. It does not assert that a ten-coordinate bank admits a five-output linear compression.

## Why there is no five-bit label costing ten inputs

Suppose one check has cost at least four. In a label of total fan-in at most ten, it is the only such check, and the four other checks cost a total of at most six. Any subset of the five output bits must be exactly balanced in all its fibers, by bijectivity on 32 shapes. Thus we may enumerate the four cheaper checks without the final check.

There are exactly four feasible four-check families up to complement of each check's trace. All four cost six, so the final check has at most four inputs. Each prefix partitions the shapes into sixteen pairs. A final parity must differ on every one of those pairs. Encode a source coordinate by its sixteen-bit pair-difference vector. A parity of at most four physical coordinates is the XOR of two vectors each made from at most two coordinates. Checking every such pair-sum set excludes the all-one target for all four prefixes. Euler's cap-three exclusion handles the other case. The [eleven-input label](https://github.com/eliottcassidy2000/math/blob/1aa7ec4489524266811a07de9eb3e2c0b6183d2b/research/gilbreath-cap-twelve-simplex-sharp-asymptotic-parity-rates.md) attains the resulting bound.

## Replay

Use A from the final wheel enumeration. The short-cost enumeration below includes every balanced trace of cost at most three, collapsing constant complements because they give identical splits.

~~~js
const W=[...A.values()];
const P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((x,j)=>((x^v[j])>>1)&1?[j]:[])));
const G=[[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]], Q=[[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,67,68],[69,70,72,73,75,77,78,80,81,83,85,86,87,89,92,94,96],[57,58,60,62,65,95,96],[35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96]], J=[57,30,132,6,152,139,15,107,69,95];
const seen=new Set(P.map(s=>s.join()));
if(!G.concat(Q).every(s=>seen.has(s.join()))||new Set(G.flat()).size!==G.flat().length)
 throw Error("wrong disjoint certificate");
const D=P.map(s=>s.filter(i=>J.includes(i)).length);
if(Math.min(...D)!==1||Math.max(...D)!==9)throw Error("ten-site bank");
const C=Array.from({length:165},(_,j)=>W.reduce((a,w,i)=>a|(((w[j]>>1)&1)<<i),0));
const norm=m=>m&1?~m:m,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const H=new Map();
for(let j=0;j<C.length;j++){const v=norm(C[j]);if(v&&!H.has(v))H.set(v,[j]);}
const E=[...H];
for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
 const x=E[i][0]^E[j][0];
 if(x&&!H.has(x))H.set(x,E[i][1].concat(E[j][1]));
}
for(const [x,p] of [...H].filter(([,p])=>p.length===2))for(const [y,q] of E){
 const z=x^y;if(z&&!H.has(z))H.set(z,p.concat(q));
}
const L=[...H].filter(([m])=>pc(m)===16).sort((a,b)=>a[1].length-b[1].length);
let n=0;
function go(S,i,k,w){
 if(k===4){
  n++;if(w!==6)throw Error("prefix cheaper than six");
  const T=C.map(x=>S.reduce((a,g,j)=>a|((pc(x&g)&1)<<j),0)), U=new Set([0,...T]);
  for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)U.add(T[i]^T[j]);
  if([...U].some(x=>U.has(x^65535)))throw Error("four-input final check exists");
  return;
 }
 for(let j=i;j<L.length;j++){
  const [m,p]=L[j];if(w+p.length*(4-k)>6)break;
  if(S.every(g=>pc(g&m)*2===pc(g)))go(S.flatMap(g=>[g&m,g&~m]),j+1,k+1,w+p.length);
 }
}
go([-1],0,0,0);
if(n!==4)throw Error("prefix count");
const F=[[39,17],[78,6],[133,30],[138,110],[152,107,57]];
if(new Set(W.map(w=>F.map(p=>p.reduce((q,j)=>q^((w[j]>>1)&1),0)).join(""))).size!==32)
 throw Error("eleven-input upper bound");
~~~

These are noiseless measurement facts about the certified finite template family, not a proof about arbitrary prime windows or Rule 30.
