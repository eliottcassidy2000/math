# The fixed one-bit ninth-gap sensor needs eventual period 15

A [nonmonotone one-bit sensor](https://github.com/eliottcassidy2000/math/blob/f52ccecf9a93871dea3a4c84689d0e2316faeddb/research/ramanujan-gilbreath-gap-nine-one-nonmonotone-bit.md) can decide first failure from the width-13 pinned four-gram record and the bit of gap 9. In contrast, [no exactly periodic sensor works](https://github.com/eliottcassidy2000/math/blob/70c37dbcafbe677a47eeea0730cc4de4464c2744/research/gilbreath-fourgram-gap-nine-no-periodic-read.md). The intermediate model now has a sharp answer:

**The least eventual period of any successful fixed binary read is 15.** At period 15, at least two values must be exceptions to its periodic tail, and those two values can be exactly **12 and 16**. One optimal rule is
```
bit(g) = 1 iff g mod 15 is 2, 4, or 8, or g is exactly 12 or 16.
```
The lower bound uses common-wheel witnesses. The upper bound permits separate starts. These are logical sensor bounds in the wheel model, not actual consecutive-prime witnesses.

## Upper certificate

Use the [36 literal-prefix templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md), which cover every first-failure disagreement. At least one possible value of gap 9 is in C={2,4,6,8,10,12,16}. On C, exact checks leave only edges {4,10}, {6,8}, {6,12}; the bit separates all three. When one endpoint x lies outside C, the mod-3 and mod-5 wheel projections allow these neighbors in C:
```
x mod 15     0   1   3   4   7   9  12
neighbor     8  16   2  10   4   8   8
```
All other residues allow none. In particular each outside residue has at most one candidate neighbor, and the displayed bit is its opposite. To certify the core graph, assign any remaining non-tail label exactly; each potentially new edge then has at most a free common tail. An already different first failure only needs checking for possible wheel lifts, independently at each prime. If both twelve-gap prefixes are still live, invert the right-edge reflections to list all tails that can lead to a difference. Equal failures before the tail cannot change.

## Lower certificate

For every witness below, the variable value x can be increased by arbitrary multiples of 23# once sufficiently large. This preserves the two pinned records and admissibility at all primes through 23; all larger primes have more residues than the combined offset set has sites. The differing first failures persist by the eventual affine calculation (each difference is affine with a fixed sign for all sufficiently large x). Thus an edge c—x can force the bit at any large represented tail value to be opposite the bit at c.

If a binary read is eventually periodic mod L, two core vertices must have **equal** bits whenever their pumped witness progressions overlap mod L. For L<15, this overlap depends only on gcd(L,23#), the squarefree radical of L. The following table covers all possibilities by divisibility. The edge 4—10 is independently realized, so its endpoints must have unequal bits.
```
radical covering    forced equalities     initial x's for the equalities
6                   4=10                  67,19
10                  4=8 and 8=10          67,27 and 9,19
11                  4=10                  97,229
13                  4=10                  97,19
14                  4=8 and 8=10          97,27 and 9,79
```
These contradictions exclude every eventual period below 15. At period 15 a pumped neighbor of 16 starts at 61≡16, so 16 must be exceptional. The realized edges 6—8 and 6—12 force equal bits at 8 and 12; a pumped neighbor of 8 starts at 27≡12, so 12 must also be exceptional. The explicit sensor attains both lower bounds.

## Lower-bound replay

```js
const Z={"lists":{"6":[[4,10,[67,19,[[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4],6,4,true],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6,true]]]],"10":[[4,8,[67,27,[[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4],6,4,true],[[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6,true]]],[8,10,[9,19,[[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8],8,6,true],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6,true]]]],"11":[[4,10,[97,229,[[1,2,4,8,16,2,4,8,97,8,16,2,4],[1,2,4,8,97,8,16,2,4,8,16,2,4],6,4,true],[[1,2,4,8,10,8,10,8,229,8,10,8,4],[1,2,4,8,10,8,229,8,10,8,10,8,4],8,6,true]]]],"13":[[4,10,[97,19,[[1,2,4,8,16,2,4,8,97,8,16,2,4],[1,2,4,8,97,8,16,2,4,8,16,2,4],6,4,true],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6,true]]]],"14":[[4,8,[97,27,[[1,2,4,8,16,2,4,8,97,8,16,2,4],[1,2,4,8,97,8,16,2,4,8,16,2,4],6,4,true],[[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6,true]]],[8,10,[9,79,[[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8],8,6,true],[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6,true]]]]},"ex":[[16,61,[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4,true]],[8,27,[[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6,true]]],"core":[["6,12",[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12,true]],["6,8",[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6,true]],["4,10",[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5,true]]]};
const P=[3,5,7,11,13,17,19,23];
const rec=a=>JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
function fail(a){for(let d=0;a.length;d++){if(a[0]!==1)return d;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return 13;}
function large(a,x){
 let r=a.map(t=>t===x?[1,0]:[0,t]);
 for(let d=0;r.length;d++){
  if(r[0][0]||r[0][1]!==1)return d;
  r=r.slice(1).map(([a,b],i)=>{let c=a-r[i][0],d=b-r[i][1];return c<0||c===0&&d<0?[-c,-d]:[c,d];});
 }
 return 13;
}
function check(c,x,[a,b,d,e],pump){
 if(rec(a)!==rec(b)||fail(a)!==d||fail(b)!==e||d===e||
 [a[8],b[8]].sort((n,m)=>n-m).join()!==[c,x].sort((n,m)=>n-m).join())throw Error("record or edge");
 const O=w=>{let t=0;return [0,...w.map(y=>t+=2*y)];};
 if(P.some(p=>new Set([...O(a),...O(b)].map(z=>z%p)).size===p))throw Error("wheel");
 if(pump&&large(a,x)===large(b,x))throw Error("eventual equality");
}
for(const [p,eq] of Object.entries(Z.lists))for(const [a,b,[x,y,s,t]] of eq){
 if(x%p!==y%p)throw Error("phase mismatch");
 check(a,x,s,true);check(b,y,t,true);
}
for(const [c,x,w] of Z.ex)check(c,x,w,true);
for(const [k,w] of Z.core)check(...k.split(",").map(Number),w,false);
```

The upper table is reproduced by assigning the free ninth label each residue independently mod 3 and 5 in the cited 36 patterns. The following independent replay checks both the residue projections and all potentially same-colored core pairs. This contrast between a periodic background and unavoidable finite marked exceptions is also the distinction in the [first-hit address audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md), the [shared-root phase archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md), and the [Pell reflection clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md).

```js
const K=[[[0,1,2,3,4,5,5,5,4,5,5,4,2],[0,1,2,3,4,5,5,4,5,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,5,5,4,5,5,5,4,2],[0,1,2,3,4,5,5,5,4,5,5,4,2],[1,2,4,8,6,12],7],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,null],7],[[0,1,2,3,4,3,5,4,3,4,3,4,5],[0,1,2,3,4,3,4,3,5,4,3,4,5],[1,2,4,8,10,12],6],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,1],[0,1,2,3,4,4,5,3,4,4,4,5,1],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,3],[0,1,2,3,4,4,5,3,4,4,4,5,3],[1,2,4,8,6,null],6],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,null,null],6],[[0,1,2,3,4,4,5,3,4,4,4,5,1],[0,1,2,3,4,4,4,5,3,4,4,5,1],[1,2,4,8,6,10],6],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,1],[0,1,2,3,4,3,5,4,3,4,3,4,1],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,3],[0,1,2,3,4,3,5,4,3,4,3,4,3],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,5],[0,1,2,3,4,3,5,4,3,4,3,4,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,0],[0,1,2,3,4,3,5,3,4,3,4,3,0],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,2],[0,1,2,3,4,3,5,3,4,3,4,3,2],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,4],[0,1,2,3,4,3,5,3,4,3,4,3,4],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,5],[0,1,2,3,4,3,5,3,4,3,4,3,5],[1,2,4,8,10,null],6],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,null,null],6],[[0,1,2,3,4,3,4,5,2,3,4,5,0],[0,1,2,3,4,5,2,3,4,3,4,5,0],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,2],[0,1,2,3,4,5,2,3,4,3,4,5,2],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,4],[0,1,2,3,4,5,2,3,4,3,4,5,4],[1,2,4,8,10,null],5],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,null,null],5],[[0,1,2,3,4,1,2,3,5,4,1,2,3],[0,1,2,3,5,4,1,2,3,4,1,2,3],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,5],[0,1,2,3,5,4,1,2,3,4,1,2,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,0],[0,1,2,3,5,1,2,3,4,1,2,3,0],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,4],[0,1,2,3,5,1,2,3,4,1,2,3,4],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,5],[0,1,2,3,5,1,2,3,4,1,2,3,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,1],[0,1,2,3,5,2,3,4,1,2,3,4,1],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,null,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,2],[0,1,2,3,5,3,4,1,2,3,4,1,2],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,5],[0,1,2,3,5,3,4,1,2,3,4,1,5],[1,2,4,8,16,null],4],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,null,null],4]], C=[2,4,6,8,10,12,16];
const expected=[8,16,0,2,10,0,0,4,0,8,0,0,8,0,0];
const bit=g=>[2,4,8].includes(g%15)||g===12||g===16;
function fail(a){for(let d=0;a.length;d++){if(a[0]!==1)return d;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return 13;}
function ex(a){
 let t=[];for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))t.push(a.at(-1));
 let S=new Set([1]);for(let z of t.reverse()){let T=new Set();for(let v of S){T.add(z+v);if(z>=v)T.add(z-v);}S=T;}return S;
}
function adm(a,b,p){
 const f=w=>{let s=0,m=1;for(let x of w){s=(s+x)%p;m|=1<<s;}return m!==(1<<p)-1;};
 return f(a)&&f(b);
}
let chart=Array.from({length:15},()=>new Set());
for(const [a,b,V] of K){
 const [alpha,beta]=[a[8],b[8]], ix=[alpha,beta].find(i=>V[i]===null);
 if(ix!==undefined){
   const c=V[ix===alpha?beta:alpha];if(!C.includes(c))throw Error("no core endpoint");
   for(let r=0;r<15;r++){
    const fit=p=>{
     let w=V.slice();w[ix]=r%p;
     function go(){let j=w.indexOf(null);if(j<0)return adm(a.map(i=>w[i]),b.map(i=>w[i]),p);
       for(let v=0;v<p;v++){w[j]=v;const yes=go();w[j]=null;if(yes)return true;}return false;
     }
     return go();
    };
    if([3,5].every(fit))chart[r].add(c);
   }
 }
 for(const x of ix===undefined?[null]:C){
   const v=V.slice();if(x!==null){if(V.includes(x))continue;v[ix]=x;}
   const h=v[alpha],j=v[beta];if(!C.includes(h)||!C.includes(j))throw Error("core");
   if(bit(h)!==bit(j))continue;
   const L=v.indexOf(null), end=a.at(-1);
   if(L!==-1&&(L!==end||a.slice(0,-1).includes(L)))throw Error("unbounded middle");
   const A=a.slice(0,-1).map(i=>v[i]),B=b.slice(0,-1).map(i=>v[i]);
   const check=t=>{if(t>0&&(L<0||!v.includes(t))&&fail([...A,t])!==fail([...B,t])&&[3,5].every(p=>adm([...A,t],[...B,t],p)))throw Error("core edge");};
   if(L<0)check(v[end]);
   else if(fail(A)!==fail(B)){
     if([3,5].every(p=>Array.from({length:p},(_,r)=>r).some(t=>adm([...A,t],[...B,t],p))))throw Error("free tail");
   }else if(fail(A)===12){for(const t of new Set([...ex(A),...ex(B)]))check(t);}
 }
}
if(chart.some((S,r)=>S.size!==(expected[r]?1:0)||expected[r]&&!S.has(expected[r])))throw Error("chart");
for(let r=0;r<15;r++)if(expected[r]&&bit(30+r)===bit(expected[r]))throw Error("color");

```
