# Residue-sensitive weights and parity strengthen the mixed Fermat bounds

With the original 21 small and 12 marked large slots retained, a fixed repair bank for the phase quotient needs at least **1,932 new distinct slots for 500 wrong replies**, and **3,882 at 1,000**. The preceding [lag-only weighted replay](https://github.com/eliottcassidy2000/math/blob/ebf7dbdaa27a1f9e940650e2960170814560c986/research/fermat_phase_weighted_physical_gap_cut_lower_bounds_20261214.md) gives 1,930 and 3,880 in the mixed bank. Other certified mixed lower bounds here: **7,788 at 2,000**, **19,535 at 5,000**, and **39,173 at 10,000**. These are lower bounds, not banks.

## Two refinements

1. The [literal cut ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/c9b74df255917cdd28911be4d0bcfc504a72e7f0/abstract-concepts/fermat-phase-quotient/physical-cross-block-cut-ledger.md) counts cuts on the 64 lifted rows, not only one representative per quotient. Weight each cross-quotient pair by its circular lag *and* the starting index modulo four, orienting by the positive shortest lag and taking start indices less than 32 at lag 32. The phase rotation by four preserves every resulting edge class, including at lag 32 where any reversal is within the same start residue. Thus the old multiplicative orbit census still applies exactly; there are 122 nonempty weight coordinates rather than 32. For small-prime columns use the same fixed compatible lifts 440, 145, 406, 255. Sum the m highest weighted cut scores of **distinct nonretained** slots over both primes. This is an upper bound on what any m queries can contribute.
2. Use the parity of each **complete** answer row, including retained slots. A cross-class pair with the same row parity has even Hamming distance, so it needs at least 2s+2 separations rather than 2s+1. There are 1,920 unweighted cross-class pairs, and any parity cut has at most 1,024 of them (indeed this is the usual bound on any cut of 64 sites). Thus at least 896 of these pairs need the extra unit, regardless of the selected bank and its parity pattern. If the minimum edge weight is u, add **896u** to the weighted demand. This remains valid with arbitrary answer-label flips: flipping a column flips every row parity, leaving coincidence unchanged. It applies to the fixed bank, not an adaptive decision tree.

The two refinements can be combined because the first prices actual available cuts, while the second prices necessary demand. The test is `sum(best m scores) + retained < (2s+1)W + 896u`, with total edge weight W. Each vector below has W=180,160. For 500 errors, the paid budget at m=1931 exceeds the baseline demand by only 18,965, insufficient for its parity surcharge 56,448. For 1,000 errors, at m=3881 the analog is 14,286 against 58,240.

This is a weighted extension of the [finite parity argument](https://github.com/eliottcassidy2000/math/blob/b196b8fa18c2b0488489ed068930c2e5d3d13091/research/fermat_phase_parity_cut_finite_brackets_20261214.md), not optimization of the parity cut or of the weight vector. The latter problem remains open within this method.

**Other archive draws.** The [anonymous Petersen probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) shows why forgetting labels can hide an entire parity choice. The [tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) takes literal incidence classes before division by sizes, the same reason not to fold modulo-four origins prematurely. The [lonely-runner pair-sum witness](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) also derives a finite, exact obstruction by retaining named pair contacts rather than an approximate density.

## Replay (integer certificate)

```js

const P=274177,Q=2521;
const B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961], I=[440,145,406,255];
const oldB=new Set(B),oldA=new Set(A);
function sqs(p){const S=new Uint8Array(p);for(let x=0;x<p;x++)S[x*x%p]=1;return S;}
const sb=sqs(P),sa=sqs(Q);
function pp(a,n,p){let z=1;for(;n;n>>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function small(k){return I.map(i=>{const n=i+8,a=pp(2,pp(2,n-1,1260),Q),C=pp(2,2*n+3,Q),x=(a+1+C*k)%Q;return sa[(x*x%Q-a*a%Q-1+2*Q)%Q];});}
function large(k){const b=[];for(let C=2**19%P,j=0;j<64;j++,C=C*4%P){const x=(2+C*k)%P;b.push(sb[(x*x-2+P)%P]);}return b;}
const G=[];for(let g=1;g<=32;g++)for(let r=0;r<4;r++){
 const E=[];for(let i=r;i<(g===32?32:64);i+=4){const j=(i+g)%64;if((i>>2)!==(j>>2)) E.push([i,j]);}
 if(E.length)G.push([g,r,E.length,E]);}
const seen=new Uint8Array(P), mult0=[], mult1=[], columns=[], retained=new Int32Array(G.length),retainedL=new Int32Array(G.length);
function add(b,m0,m1,oL,oA,isSmall){const row=G.map(([, , ,e])=>e.reduce((z,[i,j])=>z+(b[isSmall?i%4:i]^b[isSmall?j%4:j]),0));
 if(oL||oA)row.forEach((x,k)=>{retained[k]+=x*(oL+oA);retainedL[k]+=x*oL;});
 if(m1){mult0.push(m0);mult1.push(m1);columns.push(row);}
}
for(let k=1;k<P;k++)if(!seen[k]){let m=0,j=k;for(let t=0;t<16;t++,j=j*256%P){seen[j]=1;m+=oldB.has(j);}
 add(large(k),16-m,16-m,m,0,false);}
const smallCounts=new Map();for(let k=0;k<Q;k++){const b=small(k),r=b.join("");if(!smallCounts.has(r))smallCounts.set(r,[b,0,0]);smallCounts.get(r)[oldA.has(k)?2:1]++;}
for(const [b,m,o] of smallCounts.values())add(b,0,m,0,o,true);
const F=G.map((_,i)=>Uint8Array.from(columns,row=>row[i]));
const n=columns.length;
function ledger(w,s,mixed,m,full=false){
 const H=new Uint32Array(1+G.reduce((z,g,i)=>z+g[2]*w[i],0)),mult=mixed?mult1:mult0;
 let max=0;for(let j=0;j<n;j++){let h=0;for(let i=0;i<G.length;i++)h+=w[i]*F[i][j];H[h]+=mult[j];if(mult[j])max=Math.max(max,h);}
 const old=w.reduce((z,x,i)=>z+x*(mixed?retained:retainedL)[i],0),D=H.length-1;
 let c=0,l=m,t=0,R=D*(2*s+1)-old;
 for(let h=max;h>0;h--){let a=Math.min(l,H[h]),b=Math.min(H[h],Math.max(0,Math.ceil(R/h)));c+=a*h;l-=a;t+=b;R-=b*h;}
 return {max,D,old,paid:c,deficit:D*(2*s+1)-old-c,bound:t};
}

const U=[79,92,93,90,96,90,82,91,89,80,100,88,98,113,89,90,78,82,103,92,99,89,84,85,83,81,103,104,102,96,76,76,94,96,100,89,92,87,113,108,105,112,99,102,95,102,106,108,109,109,90,112,99,111,97,104,103,96,96,107,91,106,82,84,81,83,126,107,96,104,93,100,98,94,83,86,82,78,87,87,71,71,103,94,94,91,92,97,95,89,105,109,107,117,89,90,87,87,89,83,98,81,102,92,89,103,88,86,86,63,86,86,103,107,92,87,86,86,96,102,102,94],V=[82,96,97,90,110,90,80,86,85,84,92,102,93,99,94,93,80,80,100,101,99,102,87,90,89,88,106,109,110,90,76,73,101,99,95,88,88,90,110,105,105,110,92,100,92,91,99,101,109,109,99,107,108,104,97,97,99,97,89,109,90,105,85,84,86,88,125,101,99,103,94,103,105,94,84,88,85,81,92,91,80,80,97,89,95,89,89,92,94,92,101,103,99,101,96,94,95,93,81,81,94,83,94,90,88,93,81,89,85,65,92,89,101,101,87,84,95,85,96,100,102,96];
if(G.length!==122)throw Error(G.length);
for(const [w,s,m,d] of [[U,500,1931,37483],[V,1000,3881,43954],[V,2000,7787,9142],[V,5000,19534,15786],[V,10000,39172,34729]]){
 const z=ledger(w,s,true,m), bonus=896*Math.min(...w);
 if(z.D!==180160||z.deficit+bonus<=0)throw Error([s,m,z,bonus]);
}
```
