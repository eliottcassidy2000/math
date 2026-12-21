# Twenty-three indexed residues recover the seven-panel Gilbreath certificate

[Euclid's raw-data certificate](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) and [Lagrange's reduction](https://github.com/eliottcassidy2000/math/blob/fb432b983cb2ffa3d7d1d844d651a5845578d08f/research/lagrange-gilbreath-seven-panels-one-extra-residue.md) use 76 cone-start residues and one extra indexed residue. **Twenty-three** indexed residues, including any needed starts, suffice to recover all 77 tested residues and certify the seven apices. Moreover 23 is exact for recovering the old named marks (not asserted minimal for the apices alone). No starting residue, exact half-gap, endpoint span, or folded cap is assumed free. The indexed positions are labeled by their actual primes only to specify where to query; those magnitudes are not inputs to the verification.

## A path test instead of a raw-tape search

The two options in each width-four band with given parity differ by 2 in half-gap units. Their possible actual gap residues are consequently two distinct increments mod 3. Each prime residue is in {1,2}. For each adjacent position, the legal residue transitions form either (i) both off-diagonal pairs, or (ii) three pairs with one off-diagonal pair missing. Compare a candidate residue sequence to the actual one, writing x_i=1 for a changed residue. The pair (0,0) is always legal. More precisely, type (i) is equality x_i=x_(i+1); type (ii) becomes either an implication to one neighbor or a ban on changing both. A chosen mark pins x_i=0.

From position i direct an edge toward any neighbor forced to change when i changes. These are edges of a path, and the directed reachable set R(i) is an interval. Pinning any one point in that interval forces i to be correct. Conversely, if no point in it is pinned, change precisely the positions of R(i). This respects every directed implication by closure. It respects every ban on changing both endpoints because the edge with that ban has no directed arrow across it: no connected reachable interval crosses that edge. Therefore the altered residue sequence satisfies every local band test; the gap option realizing each pair of residues is unique because the two increments differ mod 3. This is an exact criterion for recovering any chosen set of residue marks, with no assumptions on folded magnitudes.

Find R(i) for each of the 77 old named marks. To meet all the intervals with the fewest reads, sort by increasing right endpoint and choose the right endpoint of each interval missed by earlier choices. The intervals which introduce a choice are pairwise disjoint, giving the matching lower bound. The same optimum applies if overlapping panels are glued before computing reachability: merge their local edges first, retaining the three separate connected regions. The panel-by-panel reconstruction already achieves that optimum.

## Replay

The following reproduces the mark list and performs a complete independent apex check. The actual prime list generates the input bands and the comparison transcript, not additional conditions on candidates. In particular an unqueried first residue can be either 1 or 2.

```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121, sieve=new Uint8Array(N+1), P=[];
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
for(let i=3;i<=N;i+=2)if(!sieve[i])P.push(i);
const starts=new Set();
const panels=specs.map(([d,p])=>{
 const e=P.indexOf(p),Q=P.slice(e-d-22,e+1);
 P.slice(e-d-22,e-d).forEach(q=>starts.add(q));
 const raw=Q.slice(1).map((q,j)=>(q-Q[j])/2);
 const bands=raw.map(x=>{const b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);});
 return {Q,bands,raw};
});
const old=new Set([...starts,1551853]);
const graph=()=>new Map();
const edge=(G,q,r)=>{if(!G.has(q))G.set(q,new Set());G.get(q).add(r);};
const merged=graph(), separate=[];
for(const {Q,bands} of panels){
 const G=graph();
 for(let i=0;i<bands.length;i++){
  const q=Q[i],r=Q[i+1],a=q%3,b=r%3;
  const ok=(x,y)=>[0,2].some(z=>(x+2*(bands[i]+z))%3===y);
  if(!ok(3-a,b)){edge(G,q,r);edge(merged,q,r);}
  if(!ok(a,3-b)){edge(G,r,q);edge(merged,r,q);}
 }
 separate.push([G,Q.filter(q=>old.has(q))]);
}
function greedy(pack){
 const I=[];
 for(const [G,names] of pack)for(const q of names){
  let a=[q],seen=new Set(a);for(const v of a)for(const r of G.get(v)??[])if(!seen.has(r)){seen.add(r);a.push(r);}
  I.push([Math.min(...a),Math.max(...a)]);
 }
 const S=[];
 for(const [l,r] of I.sort((a,b)=>a[1]-b[1]))if(!S.length||S.at(-1)<l)S.push(r);
 return S;
}
const marks=greedy(separate), hit=new Set(marks);
if(old.size!==77||marks.length!==23||greedy([[merged,[...old]]]).join()!==marks.join())
 throw Error("bad interval hit count");
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
const counts=[];
for(const {Q,bands,raw} of panels){
 const pin=Q.map(q=>hit.has(q)?q%3:0), expected=apex(raw), a=[];
 let c=0;
 function go(i,r){
  if(!r||(pin[i]&&r!==pin[i]))return;
  if(i===bands.length){++c;if(apex(a)!==expected)throw Error("bad apex");return;}
  for(const x of [bands[i],bands[i]+2]){a[i]=x;go(i+1,(r+2*x)%3);}
 }
 go(0,1);go(0,2);counts.push(c);
}
if(counts.join()!=="6,6,863,863,1337,850,850")throw Error("bad count");
console.log({marks,counts});
```

This is a finite certificate from bands, parities and a sparse residue bank. It does not imply eventual renewal on the leading prime-2 wall.


## Fourteen reads suffice when only the apices matter

Dropping the requirement to recover the old trace, we removed nine reads from the interval bank. The following is a direct finite witness (upper bound only) for the seven apices. The counts allow all band-compatible tapes satisfying the selected residues and avoiding 0 mod 3 at every indexed site. In particular we did not hold any earlier marks fixed.

```js
const sparse=new Set([8849,1446113,1446239,1446281,1446311,1446437,1551551,1551577,1551601,1551617,1551647,1551661,1551731,1551853]);
const checkSparse=[];
for(const {Q,bands,raw} of panels){
 const pin=Q.map(q=>sparse.has(q)?q%3:0), a=[], y=apex(raw);let c=0;
 function go(i,r){
  if(!r||(pin[i]&&pin[i]!==r))return;
  if(i===bands.length){++c;if(apex(a)!==y)throw Error("apex differs");return;}
  for(const x of [bands[i],bands[i]+2]){a[i]=x;go(i+1,(r+2*x)%3);}
 }
 go(0,1);go(0,2);checkSparse.push(c);
}
if(checkSparse.join()!=="1350,1350,5178,2589,1337,7650,6800")throw Error("sparse counts");
```
