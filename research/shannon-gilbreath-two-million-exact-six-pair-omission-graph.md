# Actual two-million-gap selector: exact six-pair graph at row161

This extends the [three-prime augmentation](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630/research/shannon-gilbreath-two-million-sharp161-three-prime-augmentation.md) to the **physical raw-magnitude omission** interpretation requested in the selector thread. Use the ten-prime wheel Q, every ordinary band/parity, and exact raw half-gap magnitudes except on a specified set R of erased sites. Ask whether the row161 certificate holds for every compatible complete tape. The endpoint is not supplied; the wheel independently forces the single terminal 34136077.

There are 555 complete bad diagram leaves over the 17 hot cells. For each, record all positions where the specified block options differ from the actual gap tape. Unspecified blocks may choose the actual tape, so the support thus obtained is the smallest actual difference set extending that leaf. Every bad tape contains such a set, and every such set itself has a bad witness. Remove duplicate supports (97 distinct) and inclusion supersets. The resulting exact forbidden sets are just six pairs:

- (1094423, 1094424), witness at cell 1094274 has value 2
- (1319932, 1319935), witness at cell 1319782 has value 2
- (1319944, 1319945), witness at cell 1319814 has value 6
- (1319942, 1319943), witness at cell 1319814 has value 8
- (1319942, 1319945), witness at cell 1319814 has value 6
- (1319942, 1319946), witness at cell 1319814 has value 6

No triple or larger minimal obstruction remains in this fixture. A terminal singleton also implies an even number of modified raw sites, since all nontrivial choices change the total gap by ±2. This excludes three-site minimal obstructions before any diagram calculation.

## Exact finite quota law

The forbidden graph is two isolated edges and a five-vertex tree with degree sequence 3,2,1,1,1. It has nine active physical sites, with all other N−9 sites free. The tree's independence polynomial is (1+z)^2(1+2z)+z(1+z)=1+5z+6z²+2z³, by the center-absent/center-present split. Including the two isolated edges gives

    I(z)=(1+2z)^2(1+5z+6z²+2z³)
        =1+9z+30z²+46z³+32z⁴+8z⁵.

Thus at N=2097152 and exactly r distinct omissions the *entire* success probability is [z^r](1+z)^(N−9)I(z)/binom(N,r). This is the exact prime-fixture selector, not a graphon forecast. The least number of physical exact raw reads to add to the ten-prime coarse panel for the full-row certificate is four (the graph's vertex-cover number). There are exactly eight minimum banks: choose either endpoint of each isolated edge, and the degree-three center 1319942 plus one of 1319944,1319945. Compare the alternative cost of three divisibility tests, no raw reads.

## Replay

In the streamWheel function of the linked note, keep the full factorized wheel graph and replace the final factor-collection block by the following local-cone evaluation. All other cells were already proved binary by the fixed-depth full pass; these 17 cells reconstruct the bad-leaf support bank exactly. 
```js
let supports=new Map(),cells=[1094274,1094275,1319782,1319783,1319790,1319791,1319814,1319815,1319818,1319822,1319823,1319846,1319847,1319850,1319851,1319854,1319855],witnesses=0;
function diff(v,k){const b=blocks[v],x=b.opts[k];let z=[];for(let i=0;i<x.length;i++)if(x[i]!==raw[b.a+i])z.push(b.a+i);return z}
function bad(x,j,F=[]){if(x<256){if(x>1){witnesses++;let z=[...new Set(F)].sort((a,b)=>a-b);if(!z.length)throw Error('empty');let key=z.join(',');if(!supports.has(key))supports.set(key,[j,x,z])}return}let [v,c]=nodes[x];for(let k=0;k<c.length;k++)bad(c[k],j,F.concat(diff(v,k)))}
let counts=[];for(let j of cells){let a=Uint32Array.from({length:d+1},(_,i)=>source(j+i)),b=a.slice(),n=a.length;while(n>1){for(let i=0;i<n-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];n--}let old=witnesses;bad(a[0],j);counts.push([j,witnesses-old]);gc();}
let S=[...supports.values()].sort((a,b)=>a[2].length-b[2].length),minimal=[];for(let x of S)if(!minimal.some(y=>y[2].every(t=>x[2].includes(t))))minimal.push(x);
return {witnesses,counts,distinct:S.length,minimal,terminal:[...L[N]].map(x=>pos[N]+4*x)};
```
Invoke with Q=[3,5,13,43,47,67,193,761,1223,1409], N=2097152, baseN=1048576, cut=161. The result must be 555 leaves, 97 supports, six minimal pairs. This is conditional on the exact-read bank selecting the actual tape, as intended in erasure models. It is not a universal pair reduction for all later prime prefixes.
