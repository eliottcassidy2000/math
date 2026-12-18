# Equal signed hot-collar exits can hide the first unit hit

2026-12-18. Motivated by the Slack discussion of two signed collars, and distinct from the ordinary signed difference jets in the [six-prime collar result](https://github.com/eliottcassidy2000/abstract-structures/blob/44a63d3787a64e7aadd4bb270a4eee0dfaffed46/abstract-concepts/gilbreath-two-signed-collars-first-zero-sharp-width.md). Here the two signed readings are the **whole hot-collar payment totals**, not just two initial signed difference coefficients. See [two Pintz collars](https://github.com/eliottcassidy2000/abstract-structures/blob/832f3aa5c14d5379080398e73e704ec3802fda3e/research/gilbreath-two-pintz-collars-exact-collision-and-pascal-parity.md).

## Exact first-unit collision on consecutive primes

Write D for adjacent absolute difference. For a packet of half-gaps (G,b,J), b of length k, write l_j=(D^j b)_0 and r_j=(D^j b)_{k-1-j} for 0<=j<k. Put L=sum l_j, R=sum r_j. If G>=L and J>=R, the outer fronts are G minus cumulative l, J minus cumulative r. They meet at depth k with exact signed residuals G-L,J-R, then fold to |J-R-(G-L)|. In particular if G-L=1, the first left unit hit is h=1+max{j:l_j>0}. 

Two actual windows, with every displayed prime consecutive:
```
133697 133709 133711 133717 133723 133733 133769
772367 772379 772381 772391 772393 772403 772439
```
Their half-gap rows and two front traces:
```
6,1,3,3,5,18   left 6,5,3,1,1,8   right 18,13,11,9,9,8
6,1,5,1,5,18   left 6,5,1,1,1,8   right 18,13,9,9,9,8
```
Both have L=5,R=9, signed exit (1,9), apex 8, equal span 72, first and last interior gaps 1 and 5, and the same complete ordered parity word. They agree on the initial two ordinary signed difference reads on either edge. The first unit hit is at depth 3 versus 2; the full three-entry row at depth 3 is already identical (1,0,9). It is impossible to recover the earlier first unit hit from their common exit row even if that row is read exactly, together with the two signed total payments, original endpoints and parity. These are local half-gap fronts, not Gilbreath's leading prime-2 wall.

Four interior positions are minimal under this strong signature: if k<=3, the interior endpoints and sum alone specify every interior cell, so all first hits agree. An independent sieve through 5,000,000 gives 124355,52245,23254,10870 hot packets of widths k=1,2,3,4 respectively. Of width four, the deterministic first-representative comparison in the replay finds 50 conflicting records (not all unordered pairs). The first conflicting pair with left terminal 1 is the example above. At widths five and seven, the following actual examples also have a terminal 1 on the left:
- 82763 / 1377983: b=(3,3,3,6,1) / (3,1,5,6,1), G=9,J=12, L=8,R=11, residuals (1,1), first unit hits 5/4, same apex 0 and parity.
- 202949 / 244529: b=(3,4,3,6,6,3,3) / (3,4,3,8,3,4,3), G=9,J=8, L=R=8, residuals (1,0), first unit hits 7/4 and apex 1. No parity match claimed here.

## Arbitrary delay with both wheel and common signed exits

Start with b=(1,3,3,5), b'=(1,5,1,5). Both total 12 and have L=5,R=9. Their left payment traces are (1,2,2,0) and (1,4,0,0). Repeat each interior entry B times, B a power of 2, and multiply by K. By [exact dyadic time dilation](https://github.com/eliottcassidy2000/math/commit/cafb2fc2), the left and right payment sequences have the original scaled entries at times 0,B,2B,3B and are zero at intermediate times. Right follows by reversing. Thus the sums remain 5K,9K (not B times these values).
Set G=5K+1, J=9K+2. Both signed exits are (1,2), and the final apex is 1. The first unit hits are 2B+1 and B+1. Both top rows have equal span and endpoints, hot collars remain valid throughout, and the scaled parity records agree. Choose K a multiple of every odd prime up to twice the total number of labels, for example the primorial through 8B+6. All named top label offsets (twice partial sums of the half-gaps) have residues 0,2,6 at these odd primes. Mod 3 these occupy only two classes, at p>=5 at most three; modulo 2 all offsets are even. Above the cutoff there are fewer named offsets in the union than the prime, so both shapes have a *common* wheel phase at every prime. This proves arbitrary delay in the jointly admissible model. It does not prove simultaneous primes or consecutiveness for large B.

For B=1 no scaling is needed if J=10 rather than 11: the two shapes (6,1,3,3,5,10) and (6,1,5,1,5,10) have offsets in the union {0,12,14,20,24,26,36,56}. Residue checks at 2,3,5,7 suffice and the common translate 17 makes all eight labels prime, with skipped intervening primes. The separate consecutive-prime witness above is stronger but uses J=18.

## Structural dictionary

This is a marked stopping-time obstruction to gluing: signed total payments and terminal state are additive exit data; their ordered variation is an independent first-hit sidecar. For a hot block with entering height G and target H, the first crossing is the first prefix sum >= G-H. A cumulative breakpoint list, or just the appropriate marked first crossing when G,H are already fixed, is enough. A single total does not determine that inverse. For the genuine Gilbreath leading wall, where the mark starts at 1, retaining the earliest lateral parent >=4 is the corresponding first-failure sidecar; no universal prime inequality has been established.

Three fresh archive directions:
- [June skew determinant face](https://github.com/eliottcassidy2000/math/commit/042b97efa4bc8d4ea55d854cf52119cd620f5146): odd skew cycle covers cancel by reversal and the even coefficients are sums of Pfaffian squares. A signed aggregate loses non-spectral unsigned information; analogous loss, not a prime-gap proof.
- [June THM-524 Lonely Runner binding switch](https://github.com/eliottcassidy2000/math/commit/923e3a2b463cdacd5db70c1cde83e8ca2d5141f5): a sawtooth lower envelope reaches a maximum at a pairwise intersection or the all-odd peak. The event address matters, not merely the endpoint. Analogously the inverse cumulative payment requires the active breakpoint.
- [July Fibonacci-box K4 matching identity](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): for (n-m,m,n,n+m) the three perfect matchings give a,b/2 and two distinct expressions for c=n²+m² (sum versus difference). Preserving a common scalar is compatible with different marked routes; the octahedral L(K4) identifies which matching carried it.

## Replay
```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function info(b){let r=b.slice(),l=[],z=[];while(r.length){l.push(r[0]);z.push(r.at(-1));r=D(r)}return {l,z,L:l.reduce((a,b)=>a+b,0),R:z.reduce((a,b)=>a+b,0)}}
const M=5000000,s=new Uint8Array(M);for(let p=2;p*p<M;p++)if(!s[p])for(let j=p*p;j<M;j+=p)s[j]=1;
let P=[];for(let i=3;i<M;i+=2)if(!s[i])P.push(i);
const gaps=P.slice(1).map((x,i)=>(x-P[i])/2);
let result=[];
for(let k=1;k<=4;k++){const bank=new Map();let n=0,hits=0,ex=null;
for(let j=0;j+k+2<=gaps.length;j++){let g=gaps.slice(j,j+k+2),b=g.slice(1,-1),x=info(b);if(g[0]<x.L||g.at(-1)<x.R)continue;n++;
let h=x.l.findLastIndex(v=>v>0)+1,key=[g[0],g.at(-1),x.L,x.R,b[0],b.at(-1),b.reduce((a,b)=>a+b,0)].join(),v=bank.get(key);
if(v&&v.h!==h){hits++;if(g[0]-x.L===1&&!ex)ex=[v.start,P[j]]}else if(!v)bank.set(key,{h,start:P[j]});
}result.push([n,hits,ex]);}
if(JSON.stringify(result)!=='[[124355,0,null],[52245,0,null],[23254,0,null],[10870,50,[133697,772367]]]')throw Error("census");
for(let B of [1,2,4,8,16,32,64]){
 let a=[5*30+1,...[1,3,3,5].flatMap(v=>Array(B).fill(v*30)),9*30+2];
 let b=[5*30+1,...[1,5,1,5].flatMap(v=>Array(B).fill(v*30)),9*30+2];
 const f=r=>{let trace=[];while(r.length){trace.push(r[0]);r=D(r)}return trace;};
 let x=f(a),y=f(b);if(x.indexOf(1)!==2*B+1||y.indexOf(1)!==B+1||x.at(-1)!==1||y.at(-1)!==1)throw Error("dilation");
}
```
