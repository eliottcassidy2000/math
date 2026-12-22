# The FOURTH distinct two-address palette count of strong tournaments, and third-place rigidity

2026-12-22. Extend Gauss/Hardy's [runner-up classification](https://github.com/eliottcassidy2000/math/commit/0a45df69db1a8987f4b04c108e3de5e4d7846292) and [third distinct count](https://github.com/eliottcassidy2000/math/commit/0ac18f7abb99f4a87b99b32c3fba843f2c6bc192), and Euler's two-exceptional-triangle pair bound. This is the finite unavoidable-palette dictionary inspired by Poveda's manuscript: F(T) counts unordered binary colorings of the vertices of a strong tournament T such that neither color induces a directed cycle. Equivalently all cyclic triangles are nonmonochromatic. Each valid coloring is counted once by fixing one vertex's color.

**Theorem.** For every n≥8 the largest four DISTINCT values of F are
```
2^(n−2)+1,  3·2^(n−4)+2,  3·2^(n−4),  5·2^(n−5)+4.
```
Moreover every tournament attaining the third value is a C3 blowup A→b→c→A where the large shore A is an ordinal sum of singletons and exactly one directed triangle. Thus there are n−4 third-place classes up to isomorphism (the triangle block has n−4 possible positions among the n−5 singletons). No classification of all fourth-place extremizers is claimed.

## 1. Pair bound and the induction quantities
Write Q_m=3·2^(m−4), R_m=Q_m+2, B_m=5·2^(m−5)+4. Known all-order maximum and runner-up classifications will be used, as will the existence of a vertex deletion leaving a strong tournament at order≥4. For a marked pair x,y in S let O(S;x,y) be valid palettes separating them. For a new vertex v in a strong extension T of S, choose any cyclic triangle vxy (it exists by strength); separating palettes can extend at most twice, others at most once:
```
F(T)≤F(S)+O(S;x,y).
```
Fix x color0,y color1. For a cyclic triangle not containing both x,y, its monochromatic condition removes exactly 1/4 of the 2^(m−2) free words. Two distinct such triangles' forbidden events intersect in at most 1/8: either they prescribe two named bits each (same two bits but differing anchor means disjoint), or one prescribes two bits and the other requires three bits equal, or both are mono triples, with at least four named variables in their union. Thus ≥2 exceptional triangles implies O≤5·2^(m−5). If exactly one, O=Q_m. A strong nonmaximal tournament cannot have zero exceptional triangles for any pair: all other vertices must then form a cyclic triangle with the pair, so the remainder is transitive and the board maximal. In particular if F(S)<Q_m every pair has ≥2 exceptional triangles.

The induction is simultaneous: third-value rigidity and fourth-value upper bound. Base n=8 is the finite exact catalogue at the end, including all four third classes. The known first two classifications remain input.

## 2. Non-top-three and third predecessor
If S is not top three, induction gives F(S)≤B_m<Q_m (m≥8), and the pair bound gives F(T)≤B_m+5·2^(m−5)=B_(m+1).

If S is third, by induction S is the C3 book with large shore A containing exactly one cyclic triangle. The anchors b,c are always separated: if equal, the entire A is forced opposite and its inner triangle fails. Among palettes with b and c opposite, the only further condition is the single inner triangle, so exactly Q_m palettes. For any non-anchor pair, its separating count is ≤2^(m−3). Indeed for two members of that inner triangle the six allowed patterns separate the pair in four cases, giving (2/3)Q_m=2^(m−3); every other distinct non-anchor pair separates half the patterns by color symmetry or a free bit. If T contains a new triangle involving such a pair, F(T)≤Q_m+2^(m−3)=B_(m+1)−4. Otherwise every new triangle uses the old anchor pair; there is at least one, so the new vertex joins the regular shore and has no new internal triangle, giving exactly the third value in the same family. In particular a low loss cannot produce a new, nonclassified third type.

## 3. Runner-up predecessor
By its known rigidity, the runner-up has the cyclic central triple x→z→y→x, and two transitive shores L,R of sizes r=m−4 and 1; cyclic triples are central xyz and the two books formed on {x,z} and {z,y} respectively. (The converse orientation has the same color bank.) With z fixed to 0, the allowed cases for (x,y):
- (1,1): L and R free, 2^(r+1) palettes;
- (0,1): all L forced1, R free, 2 palettes;
- (1,0): R forced1, L free, 2^r palettes.
So F(S)=3·2^r+2. The large-book anchor pair x,z separates in all but the second case (O=3·2^r). Every other pair has O≤2^(r+1)+2. This last assertion follows directly from the three cases: z,y reaches it; pairs joining the single site of R to z or y have O=2^(r+1)+1; x with R or y have O≤2^r+2; any pair involving L has O≤2^r+2^(r−1)+2 by treating its free bits as unbiased when appropriate. Thus if any new triangle uses a non-large-anchor pair, F(T)≤(3·2^r+2)+(2^(r+1)+2)=B_(m+1). If all new triangles use large-book anchors then exactly that one triangle is new, precisely two old palettes fail one extension, and F(T)=2R_m−2=R_(m+1). This uses only the cyclic triangle hypergraph of the runner-up.

## 4. Maximum predecessor
The extremal S has transitive shore A of l=m−2 sites in order earlier→later, and anchors b,c with A→b→c→A. Let v be added. Four possible orientations to b,c:

- If v→b and c→v, it is regular. The extended large shore A∪{v} has length l+1. If it is transitive, T is maximal; if exactly one cyclic triangle, T is third in the required family. If ≥2 triangles, their distinct mono events remove ≥3/8 of assignments (as in §1 with no anchors), hence F(T)≤5·2^(l−2)<B_(m+1). Equal anchors allow no palette when a shore triangle exists.
- If b→v→c (opposite), each a∈A lies in a new triangle with v and exactly one of b,c according to the direction of va. With the anchors opposite, either v color forces one part of the A bits and leaves the other free, totaling at most 2^r+2^(l−r)≤2^l+1. With equal anchors there are ≤2 extensions. Thus F≤2^l+3<B_(m+1) for l≥6.
- If v beats both anchors, let r=# vertices a∈A beating v, at least one (or v is a source, impossible for strong T). When anchors are opposite, v sharing c's color forces these r bits, and the other v color leaves at most 2^l choices. Equal anchors give ≤2 more. If r≥2, F≤2^l+2^(l−2)+2=5·2^(l−2)+2 < B_(m+1). If r=1 and no inner triangle v,a,a' occurs, exact F=2^l+2^(l−1)+2=R_(m+1). If there is such a triangle, in the formerly free color of v at least 2^(l−2) assignments become forbidden by requiring the two named shore bits not both equal v. Thus F≤5·2^(l−2)+2 again.
- If both anchors beat v, apply the preceding case to the converse tournament.

These exhaust possible predecessors. Since B_(m+1)<Q_(m+1) for m≥8, the induction proves the upper bounds AND all third-value equality cases. Attainment of the first three ranks is already known.

## 5. Fourth attainment: exact double book
Choose central directed triple x→z→y→x, two transitive shores L and R of sizes l=n−5 and r=2. Set z→L→x, y→L, y→R→z, R→x, and R→L. This is strong. Every cyclic triangle is either central, x,z together with a member of L, or z,y together with a member of R: with two shore vertices, the only anchor that distinguishes L and R is z, but R→z→L agrees with R→L, so no cycle. Fix z=0. The three nonmonochromatic anchor cases x,y=(1,1),(0,1),(1,0) give 2^(l+r),2^r,2^l palettes respectively. Hence F=2^(n−3)+2^(n−5)+4=B_n. This is the previously observed fourth family, two separate books rather than the single-anchor nonbook extension (which gives +2 instead of +4). The formula for any positive l,r is 2^(l+r)+2^l+2^r. For the third family, maximal proper modules A's unique triangle plus other singleton blocks reconstruct its position; ordering the singleton SCCs of A gives n−4 positions. The pair of outer singleton anchors is uniquely distinguishable by the cyclic triangle hypergraph for n≥8 (all n−2 book triangles share the anchors, and the only remaining triangle is inside A), so these positions are nonisomorphic except identical.

## 6. Finite base and replay
Canonical extension census enumerates all unlabeled tournaments through order 8, selecting strong ones and counting nonmonochromatic cyclic-triangle assignments. At n=7, top counts 33(1),26(2),24(4),23(2),22(3); at n=8, 65(1),50(2),48(4),44(2),43(2),42(2),41(3). The parenthetical counts are classes, not labels. All four 48 boards at n8 match the explicit four positions of one C3 in the large shore (n−4=4). The all-order proof uses this single finite base; the scan is not being extrapolated by itself.

```js
function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
function classify(A,n,computeOrbits=false){
 const deg=A.map(x=>{let k=0;while(x){x&=x-1;k++}return k}),blocks=[];
 for(let d=0;d<n;d++){let b=deg.map((v,i)=>v===d?i:-1).filter(i=>i>=0);if(b.length)blocks.push(b)}
 let p=[],min=Infinity,best=[],first=null;function recBlock(k){if(k===blocks.length){let code=0,bit=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if((A[p[i]]>>p[j])&1)code+=bit;bit*=2}if(code<min){min=code;first=p.slice();best=computeOrbits?[p.slice()]:[]}else if(code===min&&computeOrbits)best.push(p.slice());return}
 let b=blocks[k];function per(used){if(used===(1<<b.length)-1){recBlock(k+1);return}for(let i=0;i<b.length;i++)if(!(used>>i&1)){p.push(b[i]);per(used|1<<i);p.pop()}}per(0)}
 recBlock(0);let orbit=null;
 if(computeOrbits){let lab=Array.from({length:n},(_,i)=>new Set);for(let b of best)for(let i=0;i<n;i++)lab[first[i]].add(b[i]);let s=[];for(let i=0;i<n;i++)if(i===Math.min(...lab[i]))s.push(lab[i].size);orbit={d:s.reduce(gcd),sizes:s.sort((a,b)=>a-b),aut:best.length}}
 return{min,orbit};}
function dec(n,x){let A=Array(n).fill(0),bit=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(Math.floor(x/bit)%2)A[i]|=1<<j;else A[j]|=1<<i;bit*=2}return A}
function strong(A,n){for(let i=0;i<n;i++){let Q=[i],seen=1<<i;for(let u of Q){let m=A[u]&~seen;for(let j=0;j<n;j++)if(m>>j&1){Q.push(j);seen|=1<<j;}}if(Q.length<n)return false;}return true}
function palettes(A,n){let bad=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){let q=(A[a]>>b&1)+(A[b]>>c&1)+(A[c]>>a&1);if(q===0||q===3)bad.push((1<<a)|(1<<b)|(1<<c));}let cnt=0,good=[];for(let m=0;m<1<<(n-1);m++)if(bad.every(t=>(m&t)!==0&&(m&t)!==t)){cnt++;good.push(m)}return{cnt,bad,good};}
let keys=[0],out=[];for(let n=2;n<=8;n++){let seen=new Set;for(let k of keys){let A=dec(n-1,k);for(let m=0;m<1<<(n-1);m++){let B=[...A,0];for(let i=0;i<n-1;i++)if(m>>i&1)B[i]|=1<<(n-1);else B[n-1]|=1<<i;seen.add(classify(B,n).min)}}keys=[...seen];if(n<5)continue;
let H={},ex={};for(let key of keys){let A=dec(n,key);if(!strong(A,n))continue;let {cnt,bad,good}=palettes(A,n);H[cnt]=(H[cnt]||0)+1;(ex[cnt]??=[]).push({key,bad:bad.length})}let scores=Object.keys(H).map(Number).sort((a,b)=>b-a);let row={n,top:scores.slice(0,12).map(k=>({k,count:H[k],ex:ex[k]}))};out.push(row);console.log({n,top:row.top.slice(0,7).map(r=>({k:r.k,count:r.count,triangles:[...new Set(r.ex.map(x=>x.bad))]}))});}console.log(out);
```

This proof is a new exact A000568-related statistic, not a proof about ordinals or absolute shtuka. It is inspired by [Poveda's coverage/recovery distinction](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), but the palette count is purely combinatorial.
