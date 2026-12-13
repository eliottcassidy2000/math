# Noisy edge recovery in the growing seam window

Let q=2^n with n≥32. A known optimal mask is changed by editing at most t rows, each by an arbitrary binary covector, and at most e named edge answers may be wrong. For **t≤n−3**, a fixed bank with at most **4qn** probes recovers all edited rows and covectors without error for e≤3. More generally **8qn** probes handle t,e≤n, including linearly many wrong bits. In particular the first bound applies to the [whole logarithmic cost window](https://github.com/eliottcassidy2000/math/blob/ef9553e70f20221993ffbd2bad5262c967713619/research/additive-seam-logarithmic-window-exact-band-count.md), when its baseline is known and the stated repair theorem supplies an edit representation relative to that baseline. There is no claim that these banks learn an unknown baseline or minimize the number of probes.

## Local code and its exact global distance

Choose a set C of distinct nonzero directions in F₂^n. Query every unordered edge of each chosen direction, using q|C|/2 reads. Let D be the minimum nonzero Hamming weight of the linear evaluation code d↦(d(c):c∈C), taking D>0. Relative to the known mask the bit on edge xy changes by (d_x+d_y)(x+y).

For any nonzero difference between two t-row edit vectors, let S be its support of size a≤2t. Each row in S has at least D nonzero evaluations in its star. At most a−1 of their neighbors lie in S; hence at least a(D−a+1) changed queried edges go between S and its complement. Such edges are counted once. If D≥2t, this quantity is at least D on 1≤a≤2t (at the endpoints by concavity). Conversely, the unchanged input and a single edit of minimum local weight differ in exactly D answers. Thus the **exact minimum distance of the entire sparse readout is D**, not just a lower bound. The argument uses no high-girth assumption: the local distance grows with the number of edits, unlike [fixed-size sparse edit banks from high-girth circuit lifts](https://github.com/eliottcassidy2000/math/blob/e068f4a769bdcfdb2639c10d94e6a14e7a63303c/research/additive-seam-high-girth-sparse-edit-probe-banks.md).

## Direct noisy decoding

Assume D≥2(t+e). Subtract the baseline from the received answers and view the ones as edges of a graph. An unedited row is incident to at most t true changed edges, since any changed neighbor must be edited. It therefore has received degree at most t+e. An edited row contributes at least D true local evaluations; no more than t−1 of them can be lost to cancellation with other edited rows, and no more than e can be flipped by errors. Its degree is at least D−t+1−e≥t+e+1. So the **single degree threshold t+e** identifies the edited set exactly.

At each identified row, drop its edges to the other edited rows, treating at most t−1 coordinates as erased. Its surviving incident answers are evaluations of its own covector, with at most e errors. Since D>2e+t−1, there is a unique compatible codeword. Searching the q possible covectors at that row gives a polynomial-time decoder in q without any auxiliary assumption on the generator. Thus the decoder never searches over subsets of edited rows.

## A short direction set with no repeated probes

Sample h independent uniform columns in F₂^n. For any fixed nonzero covector, its h evaluations are fair independent bits. The probability of weight at most h/4 is at most 2^(−h(1−H₂(1/4))), with H₂ the binary entropy. (Bound the lower binomial sum by weighting it with the binomial probabilities at parameter 1/4.) The chance of a zero or repeated column is at most h(h+1)/(2q). Union bound these events over all nonzero covectors:
```
(q−1) 2^(−h(1−H₂(1/4))) + h(h+1)/(2q) < 1
```
for h=8n or h=16n and every n≥32, since H₂(1/4)<0.82 and both terms decrease from n=32. Thus h=8n gives D≥2n and h=16n gives D≥4n with distinct nonzero columns. If a deterministic generator choice is required, minimize the conditional expected number of violations column by column: the low-weight events are binomial tails after each fixed prefix, and the repeat and zero events are elementary uniform counts. This takes time polynomial in q (query complexity, not a near-linear construction-time claim). For all edit forms even single-edit detection requires at least qn/2 probes in any fixed bank, since the incident spans must each be all of F₂^n. The new bounds are within constant factors of this necessary scale for a growing edit budget.

The [older marked doubling chart](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md) similarly separates coordinate marking from a quotient read. Here the row labels and tested differences are needed to reconstruct each individual covector. This observation is about seam masks with a known baseline, not about resolving an unmarked tournament or constructing an absolute shtuka.

## Small exact decoder controls

The code uses the simplex directions at small q. It checks all masks from up to two edits, injectivity before noise, and exact decoding after one deterministic corruption per mask at q=16.

```js

const par=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
function ctrl(n,t,e){
 const q=1<<n,D=q/2,E=[];
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)E.push([a,b,a^b]);
 let state=241;
 const rng=x=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%x;};
 const vectors=[];
 for(let a=0;a<q;a++)for(let d=1;d<q;d++){const v=new Uint32Array(q);v[a]=d;vectors.push(v);}
 const unchanged=new Uint32Array(q);vectors.push(unchanged);
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let x=1;x<q;x++)for(let y=1;y<q;y++){
  const v=new Uint32Array(q);v[a]=x;v[b]=y;vectors.push(v);
 }
 const seen=new Set();
 function probe(v){return E.map(([a,b,g])=>par((v[a]^v[b])&g));}
 for (const v of vectors) {
   const Y=probe(v),key=Y.join('');
   if(seen.has(key))throw Error('collision');seen.add(key);
   const changed=new Set();
   while(changed.size<e)changed.add(rng(E.length));for(const i of changed)Y[i]^=1;
   const deg=new Uint32Array(q);E.forEach(([a,b],i)=>{if(Y[i]){deg[a]++;deg[b]++;}});
   const S=new Set(Array.from({length:q},(_,i)=>i).filter(i=>deg[i]>t+e));
   for(let x=0;x<q;x++)if(S.has(x)!==!!v[x])throw Error('bad support');
   for(const x of S) {
    let fits=[];
    for(let d=0;d<q;d++){
     let err=0;E.forEach(([a,b,g],i)=>{if(a===x&&!S.has(b)||b===x&&!S.has(a))err+=Y[i]^par(d&g);});
     if(err<=e)fits.push(d);
    }
    if(fits.length!==1||fits[0]!==v[x])throw Error('decode');
   }
 }
 return [q,D,t,e,vectors.length];
}
console.log([ctrl(3,2,0),ctrl(4,2,1)]);

```
