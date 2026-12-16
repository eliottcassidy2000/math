# Two-error correction on the full twenty-table Collatz board

The [T=1373 minus board](https://github.com/eliottcassidy2000/math/blob/bd555e9a396179bd98dc65de32197da9aa2bdcb4/research/collatz-moving-ratio-square-divisor-targets.md) has distance three with fourteen reads. Keeping those reads, **eleven fresh centered products are necessary and sufficient** to reach distance five. The eleven explicit factor pairs below fit the unchanged square of side 17917453517. Thus the 25 reads identify any of the full twenty named tables after up to two adversarial bit errors. The sharpness is for distinct centered products at phases through 7708, not arbitrary displaced products or adaptive methods.

## Lower bound: named twins and a one-use seam

Pair the ten tables with their corresponding twelve-shifted tables. All ten pairs have original distance exactly three, and so need two further distinctions each. No new centered product distinguishes more than two of these pairs. In the marked twin indexed seven (divisor 129), the only unused centered read that also distinguishes another twin is phase 6192. It can be used just once. Consequently at least one of the twenty required distinctions comes from a row that supplies only one; ten rows therefore cannot suffice. The finite arithmetic check includes **all** candidate fresh centers on the phase grid, even without the square/factor restriction. The other cross-pair checks are not redundant: the witness is tested on all 190 pairs.

## A separate reserve across all tables

[The one-swap reserve](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md) repairs the parity triangle. Here a triangle using **only price-zero** phases is 172, 212, 340. The largest phase 340 is minimal for an all-price-zero triangle of full four-pattern rank on this grid. These extra three products are distinct from all twenty-five distance-five reads. If an augmented centered bank is required to contain such a price-zero reserve, its minimum is fourteen added reads: the reserve supplies no twin distinctions, while the remaining reads still need eleven. This exhibits the difference between a three-way parity constraint and five-fold distance across the full tables.

A price-zero phase reads the ordinary quotient-parity word on both halves when the strip correction cannot cross an integer. These same phases therefore work in both quarter-phase charts whenever the bounded corrections meet that margin. Independently of favorable factorization, at any positive integer `v` with `U=2124v-895`, the factorizations are just `(43v,U),(53v,U),(85v,U)`, and all lie in the square when `85v<=U`. The smaller factors in the replay give a tighter physical crop at the named seed.

Three archive lenses: [paired tournament contrasts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paired-tournament-walsh-vanishing-and-one-toothpick-repair.md) motivate measuring dependence in the twin direction, not just parity rank; [matched Ferrers cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) explain why separated labels can still share the same read; [finite affine stock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-centers-weighted-cover-rigidity.md) gives the one-use partner cap.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const extra=[[3444,0,"11211062577","11607921353"],[6192,0,"15138354594","15455759982"],[5428,0,"12554568169","16337144513"],[4956,0,"12554568169","14916523251"],[5248,0,"13928895929","14236893088"],[3224,0,"10531604239","11567475634"],[6768,0,"15967270943","16016504724"],[5888,0,"14884024592","14948083436"],[6708,0,"14608354267","17351213451"],[2392,0,"9234038203","9788307386"],[5828,0,"13791990179","15967270943"]];
const triangle=[[172,0,"2523059099","2575959997"],[212,0,"2575959997","3109817029"],[340,0,"3551553155","3617417947"]];
function evalRows(rows){return rows.map(([y,b,u,w])=>{const P=BigInt(y/4)*N+BigInt(b); u=BigInt(u);w=BigInt(w);if(u<1n||u>w||w>U||P!==u*w)throw Error('factor');return P;});}
const PB=evalRows(base),PE=evalRows(extra),PT=evalRows(triangle);
if(new Set([...PB,...PE,...PT]).size!==28)throw Error('reuse');
const read=(P,m)=>Number(P/m&1n);
let D=Infinity;
for(let i=0;i<20;i++)for(let j=0;j<i;j++){D=Math.min(D,[...PB,...PE].reduce((d,P)=>d+(read(P,m[i])^read(P,m[j])),0));}
if(D!==5)throw Error('distance');
for(let i=0;i<10;i++)if(PB.reduce((d,P)=>d+(read(P,m[i])^read(P,m[i+10])),0)!==3)throw Error('base twins');
const reserved=new Set(base.filter(r=>r[1]===0).map(r=>r[0]));let partners=[];
for(let y=4;y<=7708;y+=4){if(reserved.has(y))continue;const P=BigInt(y/4)*N;
const I=a.flatMap((_,i)=>read(P,m[i])===read(P,m[i+10])?[]:[i]);if(I.length>2)throw Error('triple twin');if(I.length===2&&I.includes(7))partners.push(y);}
if(partners.join()!=='6192')throw Error('singleton twin');
const Q=new Set;
for(const d of m){let [x,y,z]=PT.map(p=>read(p,d));if((x^y)!==z)throw Error('triangle');Q.add(2*x+y);}
if(Q.size!==4)throw Error('triangle rank');
const W=y=>a.reduce((w,b,i)=>w|(Number(BigInt(y)/b&1n)<<i),0);
const pure=[];let first=0;
for(let y=4;y<=340;y+=4)if(a.every(b=>BigInt(y)%b!==0n)){
const z=W(y);
if(!first&&pure.some((x,i)=>pure.slice(0,i).some(b=>(x^b)===z&&new Set(a.map((_,k)=>2*(x>>k&1)+(b>>k&1))).size===4)))first=y;
pure.push(z);}
if(first!==340)throw Error('first radius');
```
