# One tall Gilbreath gap: the exact binary seam of the surviving height

[Gauss's one-spike example](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md) kills the slope at depth 64 but leaves height 13. [Lagrange's capped-exception result](https://github.com/eliottcassidy2000/math/blob/04839b1928a44fbf14825568fecf59c176e8b920/research/lagrange-gilbreath-single-gap-twelve-height-four-cooling.md) handles a single gap of 12. The following locates which half-gap tolls survive slope cancellation, and gives a separate size bound without any wheel.

## Exact shared-ancestry cancellation

Mark a single top entry M, with all others fixed and nonnegative. In the final affine regime of the absolute-difference triangle, label a cell hot if its slope in M is one and cool if its slope is zero. Write a hot cell as M−h and a cool cell as c. Both h and c are nonnegative. A mixed comparison adds the cool toll c to the hot deficit h; an equal-slope comparison takes the absolute difference of the two deficits or two cool heights. Thus every hot cell has a unique hot backward parent, and h is the sum of its named cool siblings along that path.

At layer t measure offset k from the hot source, so the hot positions are the submasks of t. If neighboring offsets k−1 and k are both hot, set b=v₂(k). **Their backward paths first meet exactly 2^(b+1)−1 steps back.** Consequently the next cool height is the absolute difference of two sums of sibling tolls, each over exactly that many steps. The entire earlier portion cancels; it never needs to be read. Since the sums are nonnegative, a uniform bound Q on the remaining tolls costs at most (2^(b+1)−1)Q, not twice that. More precisely use the sum of the per-layer toll caps on that short interval.

To prove the meeting law, the parent rule at row s is k→k−1 if the bit of k at v₂(s) is set, else k→k. It follows by testing k and k−1 against the submasks of s−1. Both neighbors being hot forces the lowest b+1 bits of t to be ones. During the first 2^b−1 backward steps, the upper bits are untouched: the lower b bits in k start at 0 and stay there, while those in k−1 descend from all ones to 0. The bit-b step then subtracts 1 from the k-path only. In the next 2^b−1 steps its lower bits descend from all ones to 0 while the other path stays still. They first coincide then. The lower-bit assertion follows because the all-ones address in an all-ones block initially matches the row, and the parent rule decreases that matching address at every backward step to zero.

In a full hot row t=2^m−1, half of the next-row interior seams need just the last toll (2^(m−1) seams), a quarter need three (2^(m−2)), and so on. The central seam is the only one that can need the entire t-step history. Gauss's depth-64 example uses that exact seam, offsets 31 and 32 at depth 63. The cancellation law explains why losing the slope there does not localize the remaining height.

## Uniform size budget and a sharp counterexample to a linear one

With all unmarked inputs bounded by H, the row-t hot deficit is at most F_(t+1) H and the cool height at most F_t H for t≥1. Use initial caps 0,H. The new mixed deficit is at most the sum of the previous caps, while the new equal-slope height is at most their maximum, by nonnegativity. Hence M≥F_(t+1)H suffices for the whole labeled formula through depth t: every mixed comparison then has the predicted sign, allowing equality. The actual whole-triangle cutoff is the maximum compiled hot deficit. If M is below it, some hot affine candidate is negative and therefore cannot describe the triangle.

Replacing that bound by tH already fails with binary background. At depth 12 the word 0000 M 10000011 (four zeros on the left, then the eight entries 1,0,0,0,0,0,1,1) has affine apex M−13 and whole-triangle threshold 13. This is an exact synthetic witness, not a claim that this word occurs on consecutive primes.

## Finite checks

- 265,720 adjacent hot pairs through layer 4,095 for the first-coalescence law.
- 458,752 binary-background one-spike cones through depth 14, including exact replay on both sides of the cutoff. The depth-12 witness is the first failure of tH in this binary menu.
- On consecutive primes through 20,000,000, with exactly one gap above 10 and no cap on that gap, the depth-16 maximum half-gap apex is 5 (77 windows); all 57 depth-17 windows have apex at most 1. At deeper depths through 41 the eligible windows also have apex at most 1. These sparse finite counts are not a universal cooling theorem.

```js
console.log((()=>{function fold(a){return a.slice(1).map((v,i)=>Math.abs(v-a[i]))}
function build(input,j){let b=input.map((x,i)=>+(i===j)),v=input.map((x,i)=>i===j?0:x),T=0,rows=[[b,v]];while(v.length>1){let B=[],V=[];for(let i=0;i+1<v.length;i++){B[i]=b[i]^b[i+1];V[i]=B[i]?v[i]+v[i+1]:Math.abs(v[i]-v[i+1]);if(B[i])T=Math.max(T,V[i]);}b=B;v=V;rows.push([b,v]);}return{T,rows};}
function matches(input,j,M,rows){let a=input.slice();a[j]=M;for(const [b,v] of rows){for(let i=0;i<a.length;i++)if(a[i]!== (b[i]?M-v[i]:v[i]))return false;a=fold(a);}return true;}
let checked=0,first=null;for(let d=1;d<=14;d++)for(let j=0;j<=d;j++)for(let u=0;u<(1<<d);u++){let k=0,a=Array.from({length:d+1},(_,i)=>i===j?0:(u>>k++)&1);let {T,rows}=build(a,j);if(T>d&&!first)first={d,j,a,T,apex:rows[rows.length-1]};if(!matches(a,j,T,rows)||(T>0&&matches(a,j,T-1,rows)))throw Error(JSON.stringify({d,j,a,T}));let F=0,G=1;for(let t=0;t<=d;t++){const[b,v]=rows[t];for(let i=0;i<b.length;i++)if(v[i]>(b[i]?(t===0?0:G):(t===0?1:F)))throw Error("Fib");[F,G]=[G,F+G];}checked++;}return{checked,first};})());
console.log((()=>{let pairs=0;for(let t=1;t<=4095;t++)for(let k=1;k<=t;k++){if((t&k)!==k||(t&(k-1))!==k-1)continue;let a=k,b=k-1,d=0;for(let s=t;a!==b;s--,d++){if(s<=0)throw Error("lost");let bit=s&-s;if(a&bit)a--;if(b&bit)b--;}if(d!==2*(k&-k)-1)throw Error([t,k,d]);pairs++;}return pairs;})());
const scan=(()=>{const N=20_000_000,D=42,comp=new Uint8Array(N+1);for(let a=3;a*a<=N;a+=2)if(!comp[a])for(let b=a*a;b<=N;b+=2*a)comp[b]=1;
const h=[];for(let i=5,p=3;i<=N;i+=2)if(!comp[i]){h.push((i-p)/2);p=i;}
const cnt=Array.from({length:D},()=>[0,0,0,0]), records=Array.from({length:D},()=>[null,null]);
let q=3;
for(let i=0;i<h.length;i++){let a=[],bad=0;for(let j=i;j<h.length&&j<i+D;j++){if(h[j]>5&&++bad===2)break;let x=h[j];for(let k=0;k<a.length;k++){const z=Math.abs(x-a[k]);a[k]=x;x=z}a.push(x);let c=cnt[j-i];c[bad]++;if(x>c[2+bad]){c[2+bad]=x;records[j-i][bad]=[q,h.slice(i,j+1)];}}q+=2*h[i];}
return {cnt,records};})(); console.log(scan.cnt.map((c,i)=>[i,...c]));
```
