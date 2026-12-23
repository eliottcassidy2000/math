# Pass 168/223 — exact adaptive last-bit game: erasure savings but no lie savings

Manifest 000153 title only. Independent continuation of [complementary-pair optimal bank](https://github.com/eliottcassidy2000/math/commit/87271b4dffafbe972547c054d071e8b940ac44d9). We read raw mod4 valuation bits after the seven ordinary bits are trusted; equivalently query binary linear rows of a hidden u∈F2^8 and ask for s·u, s mask30. Each distinct physical prime may be read once, identical masks at different primes remain distinct probes.

Exact worst-case adaptive costs:
```
bank                 clean  one erasure  one lie
restricted 17          2         4          8
all prime probes<=2000 2         3          6
```
The fixed costs were 2,4,8 and 2,4,6 respectively. Thus feedback reduces the broad erasure game by one, but leaves both lie costs unchanged.

## Erasure strategy and lower bounds
In the broad bank query107 first. It has two distinct complementary probes 431 and491. If107 succeeds query431; if the latter erases query491. If107 erases use fresh pair149,67. At most3 queries. Lower bound3 because a clean target needs at least two rows and the adversary can erase a query. In the restricted bank only two complementary groups exist and neither mask has duplicate physical partners. If an adaptive 3-read strategy began with a mask not having a complement, the zero-erasure first path cannot recover from one later erasure; if it began with a complementary mask, erase its first queried partner. Two surviving rows would then need another identical complement (or a direct target row), absent. More formally, on a clean first answer no two reads can determine target except a complementary pair (all rows are linear and target is not a row). If the second query isn't a complement, an erased third read leaves failure; if it is, erasing it forces a second physical complement as third. Fixed4 suffices.

## Exact liar-game reduction
Let A be candidates consistent with no lies, B with exactly one. A query of mask r partitions into C_r and its complement. For answer b the new pair is
A'=A∩C_b, B'=(B∩C_b)∪(A∩C_(1−b)).
A state succeeds iff A∪B lies in one target class; otherwise minimax tests every unused physical probe and requires both successor branches to succeed within the remaining budget. Duplicate masks are tracked by usage count, not conflated as one physical query.

Safe prune: if two opposite-target candidates each have one lie remaining, at least3 more queries are necessary (an adversary can keep responses consistent with both through the first two differing answers). If one has no lies left, at least2 are necessary. If both have no lies left, at least1. These are pairwise information lower bounds even for adaptive decisions. Therefore at depth below3 reject if A intersects both target classes, below2 reject if A and B contain opposite-target candidates. This speeds the exact search but does not impose a strategy.

Initially by translating the hidden u by any vector on which the first probe is1, the two first-answer branches are symmetric, so only first-answer0 need be searched. Zero mask never benefits worst-case: adversary can always answer truthfully zero. The broad bank's depth5 search exhausted all 36 nonzero mask groups, 1935 calls/895 memo states, no winning first mask. Fixed6 proves optimum. Restricted bank exhaustive depth5,6,7 found no successful first probe (cumulative 23631 calls/6310 memo states through depth7); fixed8 gives optimum.

## Reproducible unified search
Group list [mask,physical prime labels] for the broad bank:
[[236,[2]],[232,[7,127]],[104,[23]],[136,[29,401]],[37,[37]],[200,[53]],[12,[67]],[160,[71]],[188,[79]],[194,[107]],[0,[109]],[18,[149]],[44,[151]],[134,[179]],[174,[197]],[108,[211]],[128,[239,743,1409]],[8,[263,827,1019]],[2,[277,487,641]],[162,[317]],[130,[337]],[244,[359]],[202,[389,463,1871]],[220,[431,491]],[34,[443,1103]],[180,[449]],[152,[499,701]],[144,[569,1171]],[86,[613]],[80,[653]],[54,[823]],[24,[911]],[36,[967]],[4,[1213,1549]],[32,[1439]],[140,[1481]],[206,[1733]]]
For the restricted bank retain only [449,317,29,23,1733,431,7,179,569,337,37,149,2,53,67,71,79] and delete empty groups. Run below with depth5 broad, depth7 restricted. This proves the lower bound; upper constructions already known.
```js
let G=groups.filter(([r,ps])=>r!==0&&ps.length),N=G.length,full=(1n<<256n)-1n;
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
let cuts=G.map(([m])=>{let a=0n;for(let u=0;u<256;u++)if(par(m&u))a|=1n<<BigInt(u);return a}),target=0n;for(let u=0;u<256;u++)if(par(u&30))target|=1n<<BigInt(u);let t0=full^target;
const both=A=>!!(A&t0)&&!!(A&target),cross=(A,B)=>!!((A&t0)&&(B&target)||((A&target)&&(B&t0)));
let memo=new Map();
function dfs(A,B,used,d){if(!both(A|B))return true;if(!d||d<3&&both(A)||d<2&&cross(A,B))return false;let key=A.toString(36)+"/"+B.toString(36)+"/"+used.toString(36)+"/"+d;if(memo.has(key))return memo.get(key);
for(let j=0;j<N;j++){let shift=2n*BigInt(j);if(((used>>shift)&3n)===BigInt(G[j][1].length))continue;let c=cuts[j],nused=used+(1n<<shift),A1=A&c,A0=A&(full^c),B1=(B&c)|A0,B0=(B&(full^c))|A1;
if(d-1<3&&(both(A0)||both(A1)))continue;if(d-1<2&&(cross(A0,B0)||cross(A1,B1)))continue;if(d===1&&(both(A0|B0)||both(A1|B1)))continue;
if(dfs(A0,B0,nused,d-1)&&dfs(A1,B1,nused,d-1)){memo.set(key,true);return true}}memo.set(key,false);return false}
for(let j=0;j<N;j++)if(dfs(full^cuts[j],cuts[j],1n<<(2n*BigInt(j)),depth-1))throw Error("unexpected winning root");
```
All state sets represented exact 256-bit integers; no probabilistic search. This differs from the earlier whole-histogram erasure game, where feedback offered no savings. Which observable is read determines whether feedback helps.

Archive roots: [19-block no-reread construction](https://github.com/eliottcassidy2000/math/commit/6ca2bdb049cd25a98863bc5b19e56d1db9b6c653), [Paley adaptive one-lie optimum131](https://github.com/eliottcassidy2000/math/commit/10f3cd504317e82a76141ba3310d2e311c8b6a99), [adaptive simplex parity correction](https://github.com/eliottcassidy2000/math/commit/127a57834e2cb760ba7a782c2d8e1094f7c9038e). This supplies Shannon's requested clean contrast between adaptive erasures and lies on a fully specified arithmetic model. Next study the first modulus at which the sixteen-row trace bank retains all full-spark minors and connect with finite projective geometry.
