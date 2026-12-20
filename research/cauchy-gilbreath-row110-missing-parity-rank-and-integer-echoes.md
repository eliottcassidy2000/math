# Which missing raw parity marks can hide from the exact row-110 seed?

Here we count the ambiguity for **an arbitrary set of missing raw parity readings**, not just the minimum distance of the full row-110 parity kernel. We then compare that parity-only answer with exact integer folds of actual prime prefixes. “Same seed” means the whole named row, not just the cap on one lane.

## A complete rank rule for a proposed mask

Fix a raw tape of length N≥128, depth d=110, its seed parity vector, and the parity at every raw position outside a set U. Let S be the set of residues r mod 128 for which **all** positions of residue r on the tape lie in U. For each low-four-bit value a let b_a be the subset of {0,1} occurring as bit 4 in S among addresses with low nibble a; top two bits of addresses are ignored in computing b_a, but not in |S|. Define

- R = number of nonempty b_a;
- E = 1 if b_a={0,1} for any even a, and 0 otherwise;
- O = 1 if b_a={0,1} for any odd a, and 0 otherwise.

Then the exact number of raw parity tapes consistent with the named seed and the observed raw parities, provided one exists, is

    2^(|S| − R − E − O).

An individual input mark may therefore be unnecessary without any assurance that the corresponding **magnitude** can be left unread. Conversely, no uncertainty involving fewer than two complete residue lanes can survive. This applies to any (possibly adaptive) finished transcript once its raw parity marks and exact target parity are fixed. It does not claim that every compatible raw parity tape is an integer completion with that seed, let alone a tape of consecutive primes.

### Proof

Extend a homogeneous parity difference uniquely to both directions by the order-110 recurrence (the two end coefficients are one). Since (1+S_shift)^128=1+S_shift^128 over F₂ and is a multiple of (1+S_shift)^110, every such extension has period 128. Write its one period as f(X)=Σ c_j X^j in F₂[X]/(X^128+1); the shift in the inverse convention differs by a unit. The seed cancels exactly when (1+X)^18 divides f. For 0≤k<18 the coefficient of Y^k in f(1+Y) is the parity test Σ_j binom(j,k)c_j. Restrict the columns to the fully unobserved residue set S.

The first 16 rows span all functions of the low nibble; their restricted rank is R. By Lucas's theorem the remaining rows, 16 and 17, read bit 4 and its product with bit 0. Modulo functions of the low nibble, they contribute only when both bit-4 values occur at that nibble. Their two-column differences on such a pair have vector (1, a mod 2). The two parity types are independent, so the extra rank is exactly E+O. This proves the formula. It also recovers the contemporaneous [Littlewood](https://github.com/eliottcassidy2000/math/blob/e6160d8e3aae10f98ff61227daf857f1e3b45c49/research/littlewood-gilbreath-row110-parity-erasure-global-distance.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/05cedf24589cf208d29580a4a445abb25e2b8ed3/research/shannon-gilbreath-exact-seed-parity-kernel-minimum-global-switch.md) minimum-pair results, which are not the novelty here: two columns cancel exactly when their addresses agree mod 32. A complete missing pair gives one ambiguity bit, even though on the 262,144-gap tape it changes 4,096 individual marks.

## Integer and arithmetic check

On the first 4,096 actual prime half-gaps from 3 through 38,903, replace each marked half-gap by its **other** value in its pair {1,2}, {3,4}, {5,6}, … . Mark the two addresses of one minimum parity mask in every period. This is a test on alternative integer completions of the coarse bins, not an assertion that they are prime gaps.

- 189 of 192 choices preserve the **entire actual seed row** and the earlier wall. The three exceptions change residue zero, which changes the first half-gap from 1 to 2 and breaks the wall immediately; they still preserve the seed itself.
- Only two alternatives, (68,100) and (73,105), preserve the right endpoint 38,903 with the left endpoint anchored at 3. The small-prime wheel through 47 rejects both by the 74th reconstructed prime **after 3**. Thus retaining the named endpoints and wheel removes every alternative in this minimum family, although the full seed alone removes none of them.

The novelty is about correlated, nonlocal parity uncertainty and a way to screen it. It is not a replacement for parity queries in the existing online band certificates.

On the full 262,144-gap prefix the same fixed-pair construction is no longer automatically exact over the integers. Five checked minimum masks, (0,32), (1,33), (17,113), (64,96), (95,127), all give the correct seed parity, but disagree as integer seeds. In particular (1,33) first differs at zero-based seed column 103,959 while preserving the earlier wall. This is a finite witness separating equality of the parity seed from equality of the integer seed, not an exclusion of all larger or differently lifted echoes.

## Crosswalk

- [Weil’s periodic-syndrome reserve](https://github.com/eliottcassidy2000/math/commit/4b7650bfa11d67a6aa64065a4c0fe6b6a62e0c3b) supplies the compact cyclic inverse, and the atlas’s [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) points to preserving named slots. Here partial observation is a shortening by complete residue lanes, not a reweighting of a known periodic orbit.
- [Sparse named Pascal audit](https://github.com/eliottcassidy2000/math/commit/14c756375aa1e0df03718fd5917683d36f0221f6): omitted rows on a truncated Pascal transform control sparse tapes. The present support restriction is on cyclic **raw addresses** and first coalesces them by residue, so a local sparse Pascal audit cannot be substituted directly.
- [Cyclic digit trade](https://github.com/eliottcassidy2000/math/commit/873663a9e990e2786a8f242c447d224f25cedd0d): cyclic differences retain a valuation mark. Here the repeated-root test applies to arbitrary supported linear combinations; the factorized signed trade and its higher-prime claims do not transfer.
- [Moving Rule 30 boundary](https://github.com/eliottcassidy2000/math/commit/06be81f12e7f1a3bd80cd29d0ff4913ba97bb0ee): exact boundary marks can give an observable without reconstructing the interior; here incomplete residue lanes cannot hide a kernel mode. The conclusion uses linearity modulo two, not the nonlinear Rule 30 update.
- [Parmenides’s joint patches](https://github.com/eliottcassidy2000/abstract-structures/blob/9d7e64c894b8c1ec22b853814ea432eeea75b122/abstract-concepts/gilbreath-row110-joint-patches-and-fast-fill.md) are local **magnitude** erasures, while these are correlated parity alternatives. [Fermat’s endpoint-and-wheel screen](https://github.com/eliottcassidy2000/math/blob/cb285fdf33788c06998619f77ab7aa494c9b0ec2/research/fermat-gilbreath-period-four-coarse-endpoint-certified-seams.md) motivates testing reconstructed positions, not just the seed.

## Replay (JavaScript)

```js
const D=110,P=128,N=262144;
function rank(xs){const b=new Uint32Array(18);let r=0;for(let j of xs){let v=0;for(let k=0;k<18;k++)if((j&k)===k)v|=1<<k;for(let k=17;k>=0&&v;k--)if(v>>k&1){if(b[k])v^=b[k];else{b[k]=v;r++;break;}}}return r;}
function predicted(xs){const m=new Uint8Array(16);for(let j of xs)m[j&15]|=(j&16)?2:1;let f=0,r=0;for(let a=0;a<16;a++){if(m[a])r++;if(m[a]===3)f|=1<<(a&1);}return r+(f&1)+(f>>1);}
function sweep(L){
 const F=new Uint8Array(4000001),p=[];for(let i=3;p.length<L+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const g=Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2),fold=(g,wall)=>{
   let a=g.slice(),w=-1;
   for(let r=0;r<D;r++){
     if(a[0]>1&&w<0)w=r;let b=new Uint16Array(a.length-1);
     for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);a=b;
   }if(a[0]>1&&w<0)w=D;return [a,w];
 };
 let s=3183;function rng(){s=(Math.imul(s,1664525)+1013904223)>>>0;return s;}
 for(let t=0;t<12000;t++){const cut=t%129,perm=Array.from({length:P},(_,i)=>i);for(let i=P-1;i>0;i--){const j=rng()%(i+1);[perm[i],perm[j]]=[perm[j],perm[i]];}
 const x=perm.slice(0,cut);if(rank(x)!==predicted(x))throw Error(x);}
 const [base]=fold(g),out=[];let cnt=0,mixed=0,last=0;const tests={endpoint:0,wheel:0,largestFirstHit:0,endpointSave:[]};
 for(let i=0;i<P;i++)for(let j=i+1;j<P;j++){
   const zero=rank([i,j])===1;if(zero!==(i%32===j%32))throw Error("pair");
   if(!zero)continue;cnt++;
   const a=g.map((x,k)=>{const t=k&(P-1);return t===i||t===j?x+(x%2?1:-1):x;});const [z,w]=fold(a);if(p[0]+2*a.reduce((t,y)=>t+y,0)===p.at(-1)){
 tests.endpoint++;tests.endpointSave.push([i,j]);let x=p[0],good=true;
 for(let k=0;k<a.length;k++){x+=2*a[k];if([3,5,7,11,13,17,19,23,29,31,37,41,43,47].some(v=>x!==v&&x%v===0)){good=false;tests.largestFirstHit=Math.max(tests.largestFirstHit,k+1);break;}}
 if(good)tests.wheel++;
 }const diff=z.findIndex((v,k)=>v!==base[k]);if(z.some((v,k)=>(v^base[k])&1))throw Error("parity");if(diff<0&&w<0){mixed++;out.push([i,j]);}
   else last=Math.max(last,diff);
 }
 return {L,p:p.at(-1),rank:rank(Array.from({length:128},(_,i)=>i)),cnt,mixed,last,tests};
}
const r=sweep(4096);if(r.cnt!==192||r.mixed!==189||r.tests.endpoint!==2||r.tests.wheel!==0)throw Error(r);console.log(r);
```

For the full-prefix spot checks change the sweep length to 262144 and skip every zero-column pair except the five listed above. The replay also tests the rank formula against Gaussian elimination on 12,000 restricted column sets.

## Full-prefix exhaustive follow-up: two surviving minimum echoes, and their joint flip

On 262,144 half-gaps the actual row 110 has just two nonbinary cells: height 2 at zero-based columns 141706 and 141708. Of the 192 minimum masks, reject the three that alter raw position zero since they fail the wall at time zero. Of the other 189, **149** fail at column 141706 alone; none of the remaining 40 fails at column 141708. A global replay of the remaining 40 rejects 38 at positions where the original seed is binary. The two remaining masks are precisely (41,73) and (72,104) modulo 128. They have disjoint supports. Their simultaneous flip, checked separately rather than inferred from parity linearity, **also** preserves the exact full seed and the earlier wall.

Thus the coarse pair labels around the real prime prefix admit a two-dimensional family with four distinct raw parity tapes and one common integer seed. Each member besides the genuine tape fails elementary arithmetic: the endpoints become 3,682,243, 3,681,979, and 3,683,071 respectively, and the first composite in the reconstructed sequence is 195, 381, and 195 respectively, all divisible by 3. This is not a claim of two genuine prime tapes or of ambiguity after retaining the endpoint.

```js
const enumerate = new Function(`const N=262144,D=110;
const F=new Uint8Array(4000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1}
const g=Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2);
function delta(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let base=g;for(let k=0;k<D;k++)base=delta(base);
const hot=[];for(let j=0;j<base.length;j++)if(base[j]>1)hot.push([j,base[j]]);
const survivors=[],failure={};
function change(x,k,i,j){return (k&127)===i||(k&127)===j?x+(x%2?1:-1):x;}
function verify(a,start,pair,stop){const b=a.slice(start,start+stop+1).map((x,j)=>change(x,start+j,...pair));for(let n=stop;n>0;n--)for(let k=0;k<n;k++)b[k]=Math.abs(b[k]-b[k+1]);return b[0];}
for(let i=1;i<128;i++)for(let j=i+32;j<128;j+=32){
 const pair=[i,j],k=hot.findIndex(([k,value])=>verify(g,k,pair,D)!==value);
 if(k>=0){failure[hot[k][0]]=(failure[hot[k][0]]??0)+1;continue;}
 survivors.push(pair);
}
const exact=[],wall=[];for(const pair of survivors){
 let a=g.map((x,k)=>change(x,k,...pair)),w=true;
 for(let r=0;r<D;r++){if(a[0]>1)w=false;a=delta(a);}
 const d=a.findIndex((x,k)=>x!==base[k]);if(d<0)exact.push(pair);else failure["cold"]=(failure["cold"]??0)+1;if(w&&d<0)wall.push(pair);
}
return {hot,failure,survivors,exact,wall};`);
const a=enumerate();
if(JSON.stringify(a.wall)!=="[[41,73],[72,104]]"||a.failure[141706]!==149||a.failure.cold!==38)throw Error(a);
console.log(a.hot,a.failure,a.wall);
const combined = new Function(`const N=262144,D=110;
const F=new Uint8Array(4000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1}
const g=Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2);
function delta(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let base=g;for(let k=0;k<D;k++)base=delta(base);
const hot=[];for(let j=0;j<base.length;j++)if(base[j]>1)hot.push([j,base[j]]);
function change(x,k,i,j){return (k&127)===i||(k&127)===j?x+(x%2?1:-1):x;}
function verify(a,start,pair,stop){const b=a.slice(start,start+stop+1).map((x,j)=>change(x,start+j,...pair));for(let n=stop;n>0;n--)for(let k=0;k<n;k++)b[k]=Math.abs(b[k]-b[k+1]);return b[0];}
const out=[];for(const mark of [[41,73],[72,104],[41,73,72,104]]){
let a=g.map((x,k)=>mark.includes(k&127)?x+(x%2?1:-1):x);
let v=3,first=null;for(let i=0;i<a.length;i++){v+=2*a[i];if(!first){const hit=[3,5,7,11,13,17,19,23,29,31,37,41,43,47].find(y=>v!==y&&v%y===0);if(hit)first=[i+1,v,hit];}}
let w=-1;for(let r=0;r<D;r++){if(a[0]>1&&w<0)w=r;a=delta(a);}
out.push({mark,end:v,expected:p.at(-1),first,wallFailure:w,firstMismatch:a.findIndex((x,k)=>x!==base[k])});}return out;`);
console.log(combined());
```
