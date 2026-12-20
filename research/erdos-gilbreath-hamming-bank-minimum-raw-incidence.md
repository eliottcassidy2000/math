# The seven pooled plateau checks need exactly 15 raw-coordinate incidences

On the [actual 12-input Pascal plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), the good toggle word has support A={2,3,4,12}; all 299 words of weight at most three are bad. At fixed distance three, [Heraclitus proved seven unrestricted XOR queries are sharp](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md). What is the smallest total number of raw parity input incidences in such a seven-query bank? This counts the support of a probe, not its contiguous span, and charges each coordinate anew in each probe.

**Exact answer: 15, with maximum fan-in three.** Here is an optimal bank, written as raw coordinate sets:
```
{12}, {1,2}, {3,4}, {2,4}, {1,3}, {2,3,12}, {1,4,12}.
```
Thus arbitrary pair reads are not enough for a seven-query fixed bank, even if allowed to jump across the entire plateau. Two genuinely three-way reads suffice. Up to permutation of reports, 12 banks tie for minimum incidence, five with maximum fan-in three and seven with maximum four.

For the displayed bank the twelve toggle columns have seven-bit masks `97,7,25,45,0,0,0,0,97,97,97,97`, with least significant bit the first report. The four marked columns form a Hamming basis. Each outside column is zero or repeats one marked column. Three toggles cannot produce all four marked directions, so every bad word differs by a nonzero Hamming codeword, at distance at least three. Incidence is `1+4*2+2*3=15`. This certifies the finite seeded parity comparison, not the raw prime gaps or the infinite conjecture.

## Exhaustive lower bound

Deleting any nonempty set of marked toggles yields a bad word. Thus the four marked toggle columns span a binary [7,4,3] code. Its three-row parity check has seven nonzero distinct columns (otherwise there is a codeword of weight one or two), hence all seven nonzero three-bit columns. Normalize report order by that check matrix; enumerate the ordered bases of the resulting canonical code. To quotient the remaining report symmetry, keep one basis per signature of the weights of its 16 ordered linear combinations. This loses nothing: that signature gives the Walsh transform of the multiplicity of each of the 16 four-bit row patterns, so exactly determines the basis up to report permutation.

An outside column v must be at distance at least three from the sum of every subset of two or more of the named columns: deleting that subset and inserting the outside toggle gives a bad word. This leaves five or six possibilities per outside column in each of the 120 basis types. Now assign toggle columns V_i in decreasing order. Raw column i is the XOR of V_j over j containing i as a binary submask (indices zero-based), since the Pascal transform is involutive. Its weight is known immediately at assignment; the running incidence bound therefore prunes without losing any candidate. Finally test all 299 bad words at each surviving leaf. This uses the Hamming restriction to compress the search, and the Ferrers-like partial order of submasks to charge each raw coordinate before recursing.

```js
const pop=new Uint8Array(128);for(let i=1;i<128;i++)pop[i]=pop[i>>1]+(i&1);
const C=Array.from({length:128},(_,x)=>x).filter(x=>{let s=0;for(let j=1;j<=7;j++)if(x>>(j-1)&1)s^=j;return !s});
const indices=[1,2,3,11], unions=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>j).filter(j=>j>i&&(j&i)===i));
let seen=new Set, stats={},solutions={},best=24,nodes=0;const V=new Uint8Array(12), R=new Uint8Array(12), mask=new Uint16Array(7);
for(const a of C.slice(1))for(const b of C.slice(1))if(b!=a)for(const c of C.slice(1))if(![a,b,a^b].includes(c))for(const d of C.slice(1)){let z=[0,a,b,a^b,c,a^c,b^c,a^b^c];if(z.includes(d))continue;let W=z.concat(z.map(x=>x^d)),sig=W.map(x=>pop[x]).join('');if(seen.has(sig))continue;seen.add(sig);const A=[a,b,c,d];let extras=Array.from({length:128},(_,x)=>x).filter(v=>W.every((w,i)=>pop[i]<2||pop[w^v]>=3));if(extras.length!==5&&extras.length!==6)throw Error("extras");
const good=W[15];
const bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop[i&127]+pop[i>>7]<4);
const f=(i,cost)=>{nodes++;if(cost>best)return;if(i<0){if(bad.some(m=>{let u=good;for(let j=0;j<12;j++)if(m>>j&1)u^=V[j];return pop[u]<3;}))return;mask.fill(0);for(let j=0;j<12;j++)for(let k=0;k<7;k++)if(R[j]>>k&1)mask[k]|=1<<j;const max=Math.max(...mask.map(m=>{let w=0;for(;m;m&=m-1)w++;return w;}));if(cost<best){best=cost;stats={};solutions={};}stats[max]=(stats[max]??0)+1;solutions[max]??={mask:[...mask],C:[...V],A,extras};return;}let t=0;for(let j of unions[i])t^=V[j];let k=indices.indexOf(i);for(let v of k<0?extras:[A[k]]){R[i]=v^t;V[i]=v;f(i-1,cost+pop[R[i]]);}};f(11,0);}
console.log({best,stats,solutions,nodes,reps:seen.size});
```
