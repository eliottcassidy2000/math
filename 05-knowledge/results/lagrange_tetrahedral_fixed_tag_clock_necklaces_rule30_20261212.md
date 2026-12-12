# Fixed tetrahedral tags can retain exponentially many shortest clocks

[Shannon's fixed-tag criterion](https://github.com/eliottcassidy2000/math/commit/cd3b3b1d2c96987e203e3daf3aaac4e06be36269) finds the minimum period in each accepted orientation. The exact ambiguity of that read is much larger than the period alone suggests. Fix the tags, and one of their accepted layer orientations. If the required minimum seam length is m=2^j≥2, there are exactly

    2^(m−1)/m

inequivalent shortest optimal center clocks, up to translations of the one-dimensional clock. In the explicit fixed-tag family these are not choices of a new seed or of new tags: they are distinct packings available to the *same* tag map. At m=16 the count is 2,048 on a 480-slot clock.

## Parity-restricted necklaces

Keep Shannon's notation d for the least number of layers traversed by a tag-kernel vector. The kernel equation is equivalent to a d-periodic seam word whose ones have a specified parity p on a d-block. For d even, p=1. Let m be an exact least seam period, so m divides d. If d/m is odd, the parity of its m-block must be p. If d/m is even, p must be zero and either parity of the m-block is permitted.

The allowed primitive cyclic words, modulo rotations, correspond exactly to the clocks modulo translations. Surjectivity of the primitive tag map lifts every scalar translation to an integer vector. A vector taking one normalized stack to another must have height divisible by five, which rotates the seam word. Conversely a rotation is realized by the corresponding layer translation with its residue shift, and every projected pattern pulls back to the full invariant stack. Thus no additional quotienting of the seam word occurs for the fixed orientation.

For parity one the number of primitive length-m necklaces is

    (1/(2m)) Σ_(e|m, e odd) μ(e) 2^(m/e).

This is Möbius inversion restricted to odd repetition counts, since repeating an even number of times cannot give odd weight. For parity zero subtract that count from the usual primitive necklace count (1/m)Σ_(e|m) μ(e)2^(m/e). For the smallest clock when d is even, m is a power of two and every odd word automatically has least period m, giving the announced number.

## Rule 30 on the binary seam word

Apply one ordinary cyclic Rule 30 update to the seam bits, with the tags unchanged. For m=2 or 4, **every** shortest clock in this family stays admissible. For every power of two m≥8, **exactly half** stay admissible after one update. This counts input clocks whose images are allowed, not distinct outputs or a global-in-time claim.

To see this, Rule 30 sends x_i to x_(i−1) XOR (x_i OR x_(i+1)). The new weight modulo two is Σ x_i(1−x_(i+1)), the parity of a cyclic run count. For variables u,v∈{0,1}, the signed sum of all words, marking old and new parity, is trace(A_(u,v)^m) with

    A_(u,v)[i,j] = (−1)^(u i + v i(1−j)).

For even m the four traces at (00),(10),(01),(11) are 2^m, 0, 2^(m/2+1) cos(mπ/4), and 2^(m/2+1), respectively. In the last two cases the matrices have eigenvalues 1±i and ±√2. The count of words odd in both parities is one fourth of the first minus the next two plus the last. For m≥8 dyadic, the cosine equals one and this leaves 2^(m−2). At m=2 or 4 the count is 2^(m−1). Every old odd word is primitive, and Rule 30 commutes with rotation, so divide these counts by m. The result gives a concrete cellular-automaton transition on an arithmetic family of tetrahedral clocks without equating the two structures.

The replay forms the projected packs, verifies no two distinct necklaces are scalar translates, and checks the Rule 30 test at m=2,4,8,16.

```js
const mod=(x,n)=>(x%n+n)%n,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function representative(word,m){
 let a=word,q=word,z=(1<<m)-1;
 for(let i=1;i<m;i++){q=((q<<1)&z)|(q>>(m-1));a=Math.min(a,q);}
 return a;
}
function projectedKey(A,n){
 return A.reduce((b,a)=>{
  const c=A.map(x=>mod(x-a,n)).sort((x,y)=>x-y).join(',');
  return b===null||c<b?c:b;
 },null);
}
const T=[];
for(let x=0;x<=3;x++)for(let y=0;y+x<=3;y++)for(let z=0;z+y+x<=3;z++)T.push([x,y,z]);
const results=[];
const R30=(w,m)=>{const M=(1<<m)-1,l=((w<<1)&M)|(w>>(m-1)),r=(w>>1)|((w&1)<<(m-1));return l^(w|r);};
for(const m of [2,4,8,16]){
 const j=Math.log2(m),a=5*m,b=j%2?11:13,c=10*a-b,n=30*m;
 const addresses=T.map(([x,y,z])=>a*x+b*y+c*z),seen=new Set();let pass=0;
 for(let w=1;w<1<<m;w++)if((pc(w)&1)&&representative(w,m)===w){
  let s=0,A=[];
  for(let i=0;i<m;i++){A.push(mod(a*s+5*b*i,n));s=mod(s+2+3*(w>>i&1),6);}
  const Q=A.flatMap(v=>addresses.map(f=>mod(v+f,n)));
  if(new Set(Q).size!==20*m)throw Error('collision');
  const P=projectedKey(A,n);if(seen.has(P))throw Error('extra identification');seen.add(P);pass+=pc(R30(w,m))&1;
 }
 if(seen.size!==2**(m-1)/m)throw Error('count');
 if(pass!==(m<8?seen.size:seen.size/2))throw Error('Rule30 parity');results.push([m,seen.size,pass]);
}
console.log(results);
```
