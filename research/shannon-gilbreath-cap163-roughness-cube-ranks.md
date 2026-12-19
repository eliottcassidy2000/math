# The four cap-163 Gilbreath placements have roughness ranks 21, 17, 17, 21

Answer the question in [Parmenides's nearest-five roughness cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/73a48a2f5acf9d6b34e658ca8915286addd5aca4/concepts/local-update-global-read/gilbreath-nearest-five-two-roughness-cubes.md) for the four [least-cap placements](https://github.com/eliottcassidy2000/math/blob/95565637387310c429eb04b062455163d3b21d4f/research/nemenyi-gilbreath-five-fence-phase-cross-at-cap-163.md). By rank, mean the largest fixed named set of internal holes that can all remain rough at every finite cutoff while all original marks remain rough. This is a residue statement, not a claim of prime occurrences.

The shorter reflected pair has rank **21**, with exactly one largest named set each. They have 22 individually nonforced holes, and the only joint obstacle to keeping all 22 is prime 71. Its inclusion-minimal strike choices cover one particular hole, or a different pair. For starts (0,2346030053736,2626695451380,4018959046228,5793662827078), the singleton is 2626695451668 (offset 288 in block 3), and the pair is 2626695451438 and 5793662827306. The longer reflected pair has rank **17**: all 17 individually nonforced holes can remain rough together. This expands the size of the local-ambiguity cube from the nearest overall placement's 17 to 21 in the shortest cap-163 pair, despite the latter having a lower full guard cap.

The prime test is exact: after removing every hole h for which A union {h} fills some prime's wheel, for each p list the inclusion-minimal sets of remaining holes hit by a mark-safe residue. A prime with an empty set on that list imposes no obstruction to maximizing roughness. For p greater than the number of considered marks and holes together, an empty safe choice is guaranteed by pigeonhole. Thus the finite replay certifies all finite cutoffs, not merely the primes present in the original fence.

Under Dickson’s conjecture, each rank-r named set supports all 2^r assignments of prime/composite status in one chosen mark-and-named-hole-safe class at any fixed cutoff. To realize an assignment, prescribe a distinct new prime larger than the span, cutoff and number of marks for each designated composite site (including internal holes outside the named set if desired). These added congruences leave every designated prime site unstruck. At primes not dividing the resulting progression modulus the affine prime forms are admissible because their named offsets form a subset of the certified mark-and-hole set. At primes dividing it, the prescribed residues avoid all prime forms. Hence Dickson applies. This is a conditional combinatorial distinction, not an unconditional adjacency occurrence.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[[[0,5,0,2,2],[0,2346030053736,2626695451380,4018959046228,5793662827078]],[[0,3,2,2,1],[0,116157811266,2787932589568,5536659840838,7281081998190]],[[4,5,5,0,3],[0,1744422157350,4493149408620,7164924186924,7281081998190]],[[5,5,3,2,3],[0,1774703780850,3166967375700,3447632773342,5793662827080]]];
const P=Array.from({length:900},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
for(const [ts,d] of rows){
 const A=ts.flatMap((t,i)=>X[t].map(x=>d[i]+x));
 const H=ts.flatMap((t,i)=>Array.from({length:X[t].at(-1)-1},(_,k)=>k+1).filter(x=>!X[t].includes(x)).map(x=>d[i]+x));
 const R=P.map(p=>{const C=new Set(A.map(x=>x%p));return Array.from({length:p},(_,r)=>r).filter(r=>!C.has(r));});
 const F=H.filter(h=>!P.some((p,i)=>R[i].length===1&&R[i][0]===h%p));
 function b(x){let k=0;while(x){x&=x-1;k++;}return k;}
 function min(a){let z=[];for(const x of [...new Set(a)].sort((u,v)=>b(u)-b(v)))if(!z.some(y=>(x&y)===y))z.push(x);return z;}
 let T=[0], active=[];
 for(let i=0;i<P.length&&P[i]<=A.length+F.length;i++){
  const p=P[i],m=min(R[i].map(r=>F.reduce((q,h,j)=>q+(h%p===r?2**j:0),0)));
  if(!m[0])continue;
  T=min(T.flatMap(x=>m.map(y=>x|y)));active.push([p,m.map(q=>F.filter((h,j)=>q>>j&1))]);
 }
 const v=Math.min(...T.map(b));
 console.log(d.at(-1),F.length-v,T.filter(x=>b(x)===v).map(q=>F.filter((h,j)=>q>>j&1)),active);
}
```
