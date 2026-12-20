# Sharp fixed-interval noise law at the actual Gilbreath row 80

On the same 262,144-half-gap fixture, with standard bands and the full 47-wheel, put D=2t+e+1 for t wrong replies and e announced erasures. For **2≤D≤23**, the optimal fixed budget is **12D distinct interval bits**. In particular one announced erasure needs **24** fixed bits (vs [15 adaptive](https://github.com/eliottcassidy2000/abstract-structures/blob/5469f535568a8c410a234645d99707b0412d53c0/abstract-concepts/gilbreath-row80-sharp-fifteen-distinct-one-erasure.md)); one wrong bit needs **36**. The lower bound holds for arbitrary fixed interval locations, even with full exact sums and rereads. The upper bank uses only 24 named cuts and no repeats. For D=1 the clean answer is [14](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md), not the weaker counting bound 12. No claim is made here for D≥24.

## Exact witness packing and cut cover

I replayed all 110,284 local choices from the [47-wheel grouped frontier](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md); 4,147 change row 80. After projecting the bad choices to their nonzero cumulative-shift supports and retaining inclusion-minimal supports in each group, there are 25 supports, of which only one pair intersects, at cut 225963. Dropping one of those two gives **24 explicit bad tapes with disjoint cut supports**, each completed by the actual choices outside its own group:
```text
group  edited gap indices   affected cut layers
751 31553,31554 31554
2423 99444,99445 99445
2456 100984,100985 100985
2532 104064,104065 104065
2532 104072,104073 104073
2532 104076,104077 104077
3079 126170,126171 126171
3449 141331,141332 141332
3667 149678,149679 149679
3667 149686,149687 149687
3740 152541,152542,152547,152548 152542,152548
3868 157673,157674 157674
3972 161437,161438 161438
3972 161444,161445 161445
4029 163627,163628,163635,163636 163628,163636
4652 189714,189715 189715
4946 202316,202317 202317
5491 224658,224659 224659
5502 225277,225278 225278
5516 225962,225963,225966,225967,225969,225970,225973,225974 225963,225967,225970,225974
5732 235563,235564 235564
5732 235589,235590 235590
5732 235562,235563,235567,235568 235563,235568
6239 256418,256419 256419
```
An arbitrary exact interval sum can detect at most two of these tapes, one per endpoint. Every witness must differ from the true tape on at least D reports; otherwise erase up to e of the distinguishing positions and split the remaining ≤2t disagreements across the two lie budgets. So every fixed bank has at least 12D queries.

On the upper side take the first affected cut in every minimal support, using 225963 for both overlapping supports. All bad options move one or more of the following 24 cuts. Every compatible option has displacement zero or the indicated sign at each cut (units of two half-gaps):
```text
31554 -1
99445 -1
100985 -1
104065 1
104073 -1
104077 1
126171 1
141332 -1
149679 -1
149687 1
152542 -1
157674 1
161438 -1
161445 1
163628 1
189715 -1
202317 -1
224659 -1
225278 1
225963 -1
235563 1
235564 -1
235590 -1
256419 -1
```
These are nine positive and fifteen negative marks. In particular both signs appear, so any nonzero legal marking is nonconstant even modulo 3. This differs from the same-sign 14-packet family: that family gives a useful adaptive obstruction but not the sharp fixed-noise packing.

## Construct the bank

Arrange the 24 named cuts on an abstract cycle in increasing index order. If D=2r, take all edges of cyclic distances 1 through r. If D=2r+1, take those edges plus the antipodal matching. In either case the graph is simple, connected, D-regular and vertex-transitive. It has 12D edges. Each edge asks whether the interval between its named cuts has the actual residue mod 3. A bad mark induces a nontrivial residue-class cut, hence at least D mismatches.

For completeness, a finite connected vertex-transitive graph of degree D has edge-connectivity D. Choose a smallest side X of a minimum edge cut, with |X|≤n/2. If an automorphic image overlaps X without equality, cut submodularity forces the smaller nonempty intersection to be a minimum side (their union is proper), a contradiction. The images therefore partition the vertices. Automorphisms preserving X act transitively on it, so each of its a vertices has a common positive external degree. If a≥D, the boundary is at least a≥D. Otherwise it is at least a(D−a+1)≥D, since at most a−1 neighbors can be internal. The singleton cut attains D.

Decode by accepting if at most t unerased answers differ from the actual residues. The true tape passes; a bad completion had at least D differing answers before faults, so at least D−t−e=t+1 remain.

## Replay of the packing and signs

In the linked frontier code, change the selection condition from lastLife>112 to lastLife>0 and keep the returned v. The following companion computes the packing and verifies the upper marks against *all* choices:
```js
const C=[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,152542,157674,161438,161445,163628,189715,202317,224659,225278,225963,235563,235564,235590,256419],sign=[-1,-1,-1,1,-1,1,1,-1,-1,1,-1,1,-1,1,1,-1,-1,-1,1,-1,1,-1,-1,-1];
const groups=new Map();let bad=0;
for(const [g,t,E] of v.late){
 let k=0,h=0,hit=false;for(let i=0;i<C.length;i++){
  while(k<E.length&&E[k]<C[i])h+=v.d[E[k++]]/2;
  if(h){if(h!==sign[i])throw Error("sign");hit=true;}
 }
 if(t<=80)continue;
 if(!hit)throw Error("unhit");bad++;
 let S=[];h=0;k=0;for(let j=E[0];j<=E.at(-1);j++){
  if(E[k]===j){h+=v.d[j]/2;k++;}if(h)S.push(j+1);
 }
 if(!groups.has(g))groups.set(g,[]);groups.get(g).push(S);
}
const M=[];
for(let S of groups.values()){
 const U=[];for(let A of S.sort((a,b)=>a.length-b.length))
  if(!U.some(B=>B.every(x=>A.includes(x))))U.push(A);
 M.push(...U);
}
const hits=[];for(let i=0;i<M.length;i++)for(let j=0;j<i;j++)
 if(M[i].some(x=>M[j].includes(x)))hits.push([i,j]);
if(v.late.length!==110284||bad!==4147||M.length!==25||hits.length!==1)throw Error("packing");
```

This is an observation result for a finite nonbinary row, not a proof of prime adjacency or indefinite Gilbreath renewal.
