# A 21-board signed wheel cannot have a coordinate reflection

The [known range 21 or 28](https://github.com/eliottcassidy2000/math/blob/cf9119630bd3bc3bf5cf8588090c4e855a92de3e/research/prouhet-signed-seven-wheel-28-board-witness.md) still leaves asymmetric 21-board lists. The following parity obstruction removes every noncentral signed-coordinate involution, with or without repeats. No search over boards is needed.

Let a multiset on F_p^3 have pλ points and uniform readings in the 13 directions represented by nonzero coefficient vectors in {−1,0,1}^3 up to overall sign. Suppose λ is odd and λ<p. If an affine involution preserves the multiset, an invariant tested linear form has an odd number of fixed board occurrences in each of its p fibers: all other occurrences pair off. On the other hand, if an anti-invariant tested form is nonzero, all fixed occurrences lie in its single central fiber, which contains exactly λ board occurrences. This gives the contradiction p≤λ.

Every nonidentity, noncentral **signed-coordinate involution** has both sorts of tested forms. For a diagonal sign matrix a coordinate with each sign suffices. For a two-coordinate swap with signs, the appropriate signed sum and difference of the swapped coordinates give the two forms. Any affine translation in the involution may be removed by translating to a fixed point (the field has odd characteristic). This explains why making a 21-board bank invariant under a coordinate swap, even up to signs and translation, cannot work.

For p=7 and λ=3, combine the result with the [separate exclusion of central symmetry](https://github.com/eliottcassidy2000/math/blob/cf9119630bd3bc3bf5cf8588090c4e855a92de3e/research/prouhet-signed-seven-wheel-28-board-witness.md). A translation-invariant list at size 21 would be a union, with multiplicity, of three cosets of a line. Some tested direction must annihilate the line: after scaling its direction vector, either a coordinate is zero, two coordinates agree up to sign, or their absolute residue classes are the distinct 1,2,3 and a signed sum vanishes. That projection could then take at most three values. So nontrivial translations are excluded too, and the affine signed-coordinate stabilizer of any 21-board solution injects into the size-48 signed permutation group. Its order is odd, hence 1 or 3. The exact order-three check below leaves only completely asymmetric solutions in this group.

The useful distinction from the Hardy–Littlewood application is that this is an exact finite projection constraint rather than a bound on any prime-conditioned distribution.

## Order three is also impossible

An order-three affine signed-coordinate symmetry can be recentered and switched by coordinate signs to the ordinary coordinate cycle (x,y,z)↦(y,z,x): characteristic 7 allows averaging a fixed point, and the three signs on the cycle multiply to +1. For each residue t of x+y+z, the fiber has 49 candidate points and must contain exactly three board occurrences. The cycle has 16 nontrivial orbits and one fixed point in that fiber. Therefore the fiber chooses either one orbit or three repetitions of the fixed point: exactly 17 options.

After imposing the cycle, axes, pair sums, pair differences, and other triple signs each require checking just one representative in addition to x+y+z. Split the seven fibers as 3+4; discard partial vectors exceeding three in any of these 28 bins. There are exactly 1,810 left and 3,254 right candidates, and no complementary pair. This also covers lists with repeats. Thus any 21-board solution would have **trivial affine signed-coordinate stabilizer**, not merely lack central symmetry. The unrestricted 21-board existence question remains unresolved.

```js
const scan=()=>{
 const p=7, dirs=[[1,0,0],[1,1,0],[1,-1,0],[-1,1,1]];
 const bins=Array.from({length:7},()=>[]),seen=new Set,mod=x=>(x%7+7)%7;
 for(let a=0;a<7;a++)for(let b=0;b<7;b++)for(let c=0;c<7;c++){
  const key=100*a+10*b+c;if(seen.has(key))continue;
  const T=[[a,b,c],[b,c,a],[c,a,b]];for(const [x,y,z] of T)seen.add(100*x+10*y+z);
  const vec=new Uint8Array(28);for(let i=0;i<4;i++)for(const w of T)vec[7*i+mod(w.reduce((s,x,j)=>s+x*dirs[i][j],0))]++;
  bins[(a+b+c)%7].push({T,vec});
 }
 const H=new Map,c=new Int8Array(28),cnt=[0,0],match=[];
 function rec(i,end,side,choices){
  if(i===end){cnt[side]++;const key=side?Array.from(c,x=>3-x).join(""):c.join("");
   if(side){for(const L of H.get(key)||[])match.push([...L,...choices]);}
   else{const L=H.get(key)||[];L.push(choices);H.set(key,L);}
   return;
  }
  for(const {T,vec} of bins[i]){if(vec.some((x,j)=>x+c[j]>3))continue;
    for(let j=0;j<28;j++)c[j]+=vec[j];rec(i+1,end,side,[...choices,T]);for(let j=0;j<28;j++)c[j]-=vec[j];
  }
 }
 rec(0,3,0,[]);rec(3,7,1,[]);return {sizes:bins.map(x=>x.length),cnt,match};
};
const r=scan();
if(String(r.sizes)!=="17,17,17,17,17,17,17" || String(r.cnt)!=="1810,3254" || r.match.length)throw Error("order-three scan");
```
