# Saturated Pascal certificates: erasure cost and all optimal reveal orders

[Hadamard's 35-lane witness](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) attains the information lower bound. [Euler's meet criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) classifies equality. The same coordinate change gives the **exact erasure loss** and **all lane reveal orders optimal at every prefix**, without the eight-cell local enumeration.

## The fiber coordinates

For Q a set of raw lanes read and v an output address, the column signature of v is the set of u∈Q containing v as a bitwise subset. A nonempty signature equals that of its meet, the bitwise AND of all its elements. Conversely every nonempty intersection of read lanes occurs as this meet and gives a distinct nonzero signature. When Q is meet-closed, the nonzero signatures are therefore indexed by Q itself. Let z_m be the parity of outputs in the fiber with meet m. The measured vector is

    b_u = XOR_(m in Q, m subset u) z_m.

The triangular matrix Z_Q of this equation is invertible. Outcomes within each fiber are unrestricted except for its bit, so minimum possible output weight is exactly wt(z), with one paid cell for each odd fiber. The empty-signature fiber may be set to zero.

For context the equality criterion also follows in any full-rank system of k binary equations: choose pivot columns; if one pivot bit in the syndrome representation vanishes, there is a completion using fewer than k. If all are one and any other column is the sum of ≥2 pivots, replace them by that column to save weight. Thus equality requires the nonzero columns to repeat the pivot signatures, with each pivot used. This becomes precisely meet closure and z=1 on Pascal reads.

## Erasing measured lanes

Start with a saturated set Q, hence z=1. If E⊆Q is a set of lost read lanes, use the **original** Q-fiber partition and allow b to vary by a vector supported on E. Put c_u=Z_Q^{-1} e_u, the binary Möbius column for the lost read u. Then

    post-erasure guaranteed weight
      = |Q| − max { wt(c) : c lies in span over F2 of {c_u:u in E} }.

Every compatible syndrome is 1+c, each fiber can realize its bit with the fewest outputs independently, and conversely none can do better. This is an exact formula for supplied erasures, not a guarantee that selecting a different new lane cannot repair an erasure.

For Hadamard's actual 35-lane witness, one lost lane can cost up to **16** paid drivers (lanes 40 or 248), dropping the guarantee to 19. Those two together cost 32, dropping the guarantee to **3**. Across all single erasures the frequencies for losses 1,2,4,6,8,14,16 are 1,11,14,1,5,1,2. Across all 595 pairs the unique worst pair is {40,248}; the best pair loses only 2. The loss counts refer to the actual calibrated certificate with unread outputs unrestricted, not to changed primes.

## Optimal reveal orders

A lower ideal R inside Q is meet-closed: the meet of two of its elements lies below them and belongs to Q. For every read u∈R it has the same lower elements as Q, so its measured b_u is still the restricted Pascal transform of ones. Thus every initial segment of any linear extension of Q is saturated. Conversely if two successive prefixes are saturated, adding u underneath any previously read v would toggle the required parity of the number of read predecessors of v, while its observed bit stays fixed. Hence no such insertion is possible. The orders that are optimal at each prefix, through this fixed Q, are **exactly the linear extensions** of its inclusion poset.

The 35-lane Q has **2,502 lower ideals** and **2,510,756,265,860,246,624** all-prefix optimal lane orders. Its fiber sizes are 4 (16 fibers), 8 (4), 16 (3), 24 (2), and 32 (10); they partition all 512 outputs. The replay computes the extension count by dynamic programming on ideals and all one- and two-lane erasures by explicit inverse columns. It does not enumerate all possible saturated read sets for these data.

Archive transfers: [the Golay/supersingular triples archive](https://github.com/eliottcassidy2000/math/blob/994f05cf6c7eba021bf596cb13ba738542786960/07-reflections/supersingularity-triples.md) suggested pricing loss of a mark rather than assuming equal-sized registers have equal erasure cost; [the four-uniform divisor Möbius enumerator](https://github.com/eliottcassidy2000/math/blob/c98cc60c47fe471b7a692de3183ab8fccfbaf6cb/04-computation/a051240_closedform_v3.py) supplied the change from subset labels to inverse columns; and [the Pollock coherent shell gluing](https://github.com/eliottcassidy2000/math/blob/fdaa35934b752b6699189c98b36564a033254c2f/05-knowledge/results/pollock_ferrers_local_moves_20261203/OGLUE.md) suggested asking which certificates can be nested at *every* intermediate size. These independent subjects do not establish a general prime distribution law or a Gilbreath proof.

```js
const N=8192,L=512,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const lane=new Uint8Array(L);
for(let v=0;v<L;v++)for(let q=h;;q=(q-1)&h){lane[v]^=((p[N-q*L-v]-1)>>1)&1;if(!q)break;}
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const n=Q.length,pc=(x)=>{let a=0;for(;x;x&=x-1n)a++;return a;};
const sub=(a,b)=>(a&b)===a;
const req=Q.map((u,j)=>Q.reduce((m,v,i)=>i!==j&&sub(v,u)?m|(1n<<BigInt(i)):m,0n));
function solve(b){let z=[];for(let i=0;i<n;i++){let v=b[i];for(let j=0;j<i;j++)if(sub(Q[j],Q[i]))v^=z[j];z.push(v);}return z;}
for(let u of Q)for(let v of Q)if(!Q.includes(u&v))throw Error("meet");
if(solve(Q.map(q=>lane[q])).some(x=>x!==1)||p[N]!==84047)throw Error("marked fixture");
const fibers=new Map;
for(let v=0;v<L;v++){
 let q=Q.filter(u=>sub(v,u));if(!q.length)continue;
 const m=q.reduce((a,b)=>a&b);fibers.set(m,(fibers.get(m)||0)+1);
}
const erasure=Q.map((u,i)=>[u,solve(Q.map((v,j)=>+(i===j))).reduce((x,y)=>x+y,0)]);
const counts={};for(const [u,k] of erasure)counts[k]=(counts[k]||0)+1;
const hist={};for(const k of fibers.values())hist[k]=(hist[k]||0)+1;
const memo=new Map,full=(1n<<BigInt(n))-1n;
function orders(S){
 if(S===full)return 1n;if(memo.has(S))return memo.get(S);let out=0n;
 for(let i=0;i<n;i++){const x=1n<<BigInt(i);if(!(S&x)&&(S&req[i])===req[i])out+=orders(S|x);}
 memo.set(S,out);return out;
}
const chains=orders(0n);const cols=Q.map((_,i)=>solve(Q.map((v,j)=>+(i===j))).reduce((a,b,j)=>a|(BigInt(b)<<BigInt(j)),0n));let worst2=0,pairs=[],low2=Infinity,h2={};for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const z=Math.max(pc(cols[i]),pc(cols[j]),pc(cols[i]^cols[j]));h2[z]=(h2[z]||0)+1;if(z>worst2){worst2=z;pairs=[];}if(z===worst2)pairs.push([Q[i],Q[j]]);low2=Math.min(low2,z);}
const ans={n,counts,hist,worst2,pairs,low2,h2,nIdeals:memo.size+1,chains:String(chains),worst:erasure.filter(x=>x[1]===Math.max(...erasure.map(y=>y[1]))),zeros:L-[...fibers.values()].reduce((a,b)=>a+b,0)};if(ans.nIdeals!==2502||ans.chains!=='2510756265860246624'||ans.worst2!==32||ans.pairs.flat().join()!=='40,248'||ans.zeros!==0)throw Error('fixture');console.log(ans);
```
