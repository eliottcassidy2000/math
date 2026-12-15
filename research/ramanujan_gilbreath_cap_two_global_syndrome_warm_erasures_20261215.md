# The cap-two global screen is a Pascal syndrome with warm erasures

The [binary Pascal syndrome](https://github.com/eliottcassidy2000/math/commit/e6d471164cae93e88806973a8e52628fb89eddaf) keeps every pin on a common binary seed. The exact extension below applies when a supplied seed row is certified only in {0,1,2}, with pins at arbitrary depths. It preserves overlap globally, unlike intersecting separate finite cones.

Use independent binary coordinates p_i and y_i and decode the seed as x_i=1 if p_i=1, and x_i=2y_i otherwise. The value of y_i at an odd site does not matter. For each pinned cell let S be its Pascal support over F_2 and I its full source interval. Let v be its prescribed height. First solve the affine system
```
Σ_(i∈S) p_i = v mod 2,   and   p_i=0 on I for every v=2.
```
For a candidate p in this affine space, call a zero-height pin warm if I contains some p_i=1. Form A from the S rows of all even-height pins (0 or 2), and c with c_j=1 only for the 2-pins. Let H be any matrix whose rows span the left kernel of A over F_2. Then the exact additional test is
```
H c belongs to the span of the columns H_j for the warm zero pins j.
```
Neither A nor H depends on the candidate p. In particular the test is polynomial for a fixed parity tape, or exact by enumeration over the remaining affine parity freedom. If all pins are 0/1, then c=0 and the ordinary parity system alone works (choose all y_i=0).

**Proof.** A hull with any odd leaf cannot reach height 2 by the [binary top-height hull law](https://github.com/eliottcassidy2000/math/commit/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7). Its output is exactly its Pascal parity. A wholly even hull instead has output 2 times the Pascal XOR of its y's. Thus a warm zero pin drops its high-bit equation, and every other even pin enforces it. Equivalently Ay=c+e for some discrepancy e supported on the warm zero-pin set. Since ker H=im A, such y and e exist exactly under the displayed test. This also reconstructs one whole compatible seed, not merely its possible apexes. A dual contradiction is a row vector λ with λHc=1 and λH_j=0 for every warm zero pin. For any viable parity tape at least one full hull from the offending zero-pin support must be warm.

**A canceled Pascal address can be forced.** Take a seed of length three, pin its endpoints to 2 and 0, and pin its depth-two apex to zero. The middle seed slot has coefficient zero mod two in the apex stencil. Nevertheless it must be odd, hence 1: if it were even, the hull would be all-even and its apex would be 2. Equivalently the high syndrome can be cleared only by warming the zero-apex equation. This is not captured by a parity-only solve, independent high-bit solves, or a support that forgets the interior zero coefficient.

**Exact number of seeds and conflict-directed parity search.** For any feasible parity p the number of distinct seeds above it is 2^(n−wt(p)−rank A_cold), where A_cold consists of the 2-pin rows and the zero-pin rows whose hull is wholly even. All those rows are supported on even sites. Subtracting wt(p) counts the physical seeds rather than the redundant y-bits at odd positions. The total count is the sum over feasible parities. Equivalently these active rows decompose by maximal even runs; compare the [fixed-parity screen and supports](https://github.com/eliottcassidy2000/each-problem/commit/8b120796ae8445e89db7f5a5f2224889a3741239). To avoid blindly looping over p, solve the affine parity pins, test a candidate by high syndrome, and if it fails add the disjunction that at least one seed bit in the offending union of zero hulls is odd. This clause is necessary for every compatible seed and excludes the failed p. Its use is an exact finite search reduction, not a polynomial-time claim when the parity is unknown.

This is complementary to the [exact cap-two streaming memory](https://github.com/eliottcassidy2000/math/commit/352f1006226578b5214557c62e7abe787976b8b2): one method uses local depth, the other affine parity freedom and a fixed syndrome. Neither certifies the required seed cap for the infinite prime tape.

## Replay
The direct remaining-row solve (equivalent to the syndrome criterion) agrees with full integer seed enumeration on 2,700 masked pin systems.
```js
let seed=718; const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
function par(x){let v=0;while(x){v^=1;x&=x-1}return v}
function fold(a){while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0]}
function solve(n,pins){
 for(let p=0;p<1<<n;p++){
  const B=Array(n).fill(0);let ok=true;
  for(const [i,t,z,s,h] of pins){
   if(par(s&p)!==(z&1)||z===2&&(p&h)){ok=false;break}
   if(z===1||p&h)continue;
   let row=s|((z===2?1:0)<<n);
   for(let k=0;k<n;k++)if(row>>k&1){if(B[k])row^=B[k];else{B[k]=row;row=0;break}}
   if(row){ok=false;break}
  }
  if(ok)return true;
 }
 return false;
}
let checked=0;
for(let n=1;n<=6;n++){
 const words=Array.from({length:3**n},(_,j)=>Array.from({length:n},(_,i)=>Math.floor(j/3**i)%3));
 for(let k=0;k<450;k++){
  const pins=[];
  for(let t=0;t<n;t++)for(let i=0;i+t<n;i++)if(rand()%5===0){
   let s=0;for(let j=0;j<=t;j++)if((j&t)===j)s|=1<<(i+j);
   pins.push([i,t,(rand()>>>9)%3,s,((1<<(t+1))-1)<<i]);
  }
  const want=words.some(a=>pins.every(([i,t,z])=>fold(a.slice(i,i+t+1))===z));
  if(solve(n,pins)!==want)throw [n,pins,want];checked++;
 }
}
console.log(checked);
```
