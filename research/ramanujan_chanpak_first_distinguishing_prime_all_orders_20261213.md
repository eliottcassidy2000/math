# The first prime cofactor with a distinguishing fixed vertex is 9,777,541

**Theorem (all tournament orders).** Let g be an order-seven automorphism of a tournament of Hamilton-path count H = 7p, with p prime. Require that g move at least two seven-orbits and that a fixed vertex see two of those orbits in opposite directions. Then p ≥ **9,777,541**. At equality there are exactly two moved orbits. The strong component containing them is the unique 15-vertex core with a distinguishing fixed vertex at this height. All other components are singleton padding. In particular no larger strong board gives an earlier prime than the best 15-vertex board. This statement does not restrict witnesses in which the rotating pair is a module, or witnesses with one moved orbit.

The finite 15-vertex threshold and the unique core come from [Lagrange's census](https://github.com/eliottcassidy2000/math/blob/f839694d32f3eaca0422ec0fc06a8f0cdc2aecef/research/chanpak_two_seven_orbit_classes_first_distinguishing_prime_20261213.md), reproduced here at the relevant heights. The new step here is an endpoint-tensor extension gate for arbitrarily many additional fixed vertices. [Hadamard independently reaches the same global threshold by a related scan and constructs the lower paired witness](https://github.com/eliottcassidy2000/math/blob/0ab314f07a462c2c8aa9494850bb7e990c338c2c/research/chanpak_first_distinguishing_vertex_global_prime_pair_20261213.md).

## Reduce to a single distinguishing core

By the [old orbit spectrum proof](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/session196/orbit-spectrum/PROOF.md), stabilizers act freely on directed Hamilton words and path counts multiply over ordered strongly connected components. If the mixed-seam graph on the moved orbits were disconnected, one could rotate independently on each component (cross-component seams are constant, and fixed vertices see each moved orbit uniformly). Then 49 divides H. At p = 7 this is already impossible, since even one seven-orbit has at least 175 paths. Thus the mixed-seam graph is connected.

When there are at least three moved orbits, pack a mixed pair first and a third orbit second. The pair has at least 4,698,337 paths, by [Euler's census](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524). Any seven-orbit has at least 175. By [Busch's disjoint-path merge, Lemma 2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=3), one path from each disjoint block can be merged retaining the two orders, so a mixed pair and a third force at least 822,208,975 paths. This exceeds the candidate height 68,442,787, so there are exactly two moved orbits. Their seam is mixed. Together with a distinguishing fixed vertex they form a strong 15-site core U: each orbit is strong, the seam goes both ways, and the marked fixed vertex has an in- and an out-neighbor in the pair.

## Exclude all extensions below the candidate

Suppose H ≤ 68,442,787. Then U itself has at most that many paths by induced monotonicity. A new fixed vertex z with mixed adjacency to U can have only six nonconstant patterns: z is uniform on each moving orbit and the remaining distinguished site is a singleton. Compute H(U+z) for these six patterns for every 15-site U in the budget. **All 264 patterns on the 44 reduced core presentations** have count at least **69,345,269**. This is sufficient to exclude any z mixed on U at the target height. The minimum is exact within these 44 presentations; no lower-bound extrapolation outside the filter is required.

If U is properly contained in its strong component and no exterior vertex is mixed on U, it is a module there. The strong quotient contains a directed triangle through the module slot (take a shortest cycle through it). Lifting that triangle gives at least 17H(U) paths: there are three placements of an uninterrupted U-path, and the 14 gaps of each U-path give distinct two-run fillings of U in a split placement. Since H(U) ≥ 20,417,859, this case also exceeds the budget. Hence U is its whole strong component. Every other nontrivial component would give a factor greater than one in H/7, as H(U)/7 is an integer greater than one, contradicting primality. The only extensions at a prime are transitive padding.

## Counting the extension without six separate Hamilton computations

For S ⊆ U, keep the number E_i(S) of complete directed paths on S ending in one of the three vertex types i (first orbit, second orbit, old fixed vertex). Keep B_j similarly for starts, using the reverse tournament. Put an extra type ∗ at the empty endpoint, with mass one only on the empty subset. The tensor
```
C_ij = sum over S ⊆ U of E_i(S) B_j(U minus S)
```
determines all six extensions. Include a coefficient precisely when z loses to type i and beats type j; ∗ is always allowed. The inverse cuts any extended word at its one occurrence of z, so the contraction counts each word once. The unmarked scalar H(U) is not what controls extension. This is a small transfer of the earlier [marked orbit–path-cover interface](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/session196/orbit-spectrum/PROOF.md) and makes the all-order exclusion finite without assuming a bound on board size.

The attached exact replay uses modular seven-step masks and necklace representatives from the cited Euler calculation; simultaneous multiplication and separate origins preserve the two fixed-vertex signs. It also checks the gate by an independent ordinary 16-vertex subset count on twelve settings and checks the exhibited 15-vertex prime witness by another ordinary subset count. Path counts here are well inside the exact binary64 integer range. The result leaves open both unrestricted Chan–Pak lanes and the later distinguishing-prime spectrum.

## Replay (JavaScript)
```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Int32Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);

function rows(a,b,s,t=0){
  const m=14+(t===3?2:t?1:0),R=new Uint32Array(m);
  const arc=(i,j)=>{R[i]|=1<<j};
  for(let i=0;i<7;i++){
    for(const d of a)arc(i,(i+d)%7);
    for(const d of b)arc(7+i,7+(i+d)%7);
    for(let d=0;d<7;d++)if(s>>d&1)arc(i,7+(i+d)%7);else arc(7+(i+d)%7,i);
    if(t===1){arc(i,14);arc(14,7+i)}
    if(t===2){arc(7+i,14);arc(14,i)}
  }
  if(t===3){for(let i=0;i<14;i++){arc(i,14);arc(15,i)}arc(14,15)}
  return Array.from(R);
}
function whole(R){const n=R.length,F=DP(R),M=(1<<n)-1;return F.slice(M*n).reduce((a,b)=>a+b,0)}
function DP(R){
 const n=R.length,M=(1<<n)-1,F=new Float64Array((M+1)*n);
 for(let i=0;i<n;i++)F[(1<<i)*n+i]=1;
 for(let m=1;m<=M;m++)for(let x=m;x;x&=x-1){
  let i=31-Math.clz32(x&-x),v=F[m*n+i];
  if(!v)continue;
  for(let y=R[i]&~m;y;y&=y-1){let b=y&-y,j=31-Math.clz32(b);F[(m|b)*n+j]+=v}
 }
 return F;
}
function extend15(R){
 const n=15,M=32767, rev=R.map((x,i)=>M^(1<<i)^x), F=DP(R),B=DP(rev);
 const q=new Array(16).fill(0);const type=i=>i<7?0:i<14?1:2;
 for(let m=0;m<=M;m++){
   const t=M^m,x=[0,0,0,+(m===0)],y=[0,0,0,+(t===0)];
   for(let i=0;i<n;i++){x[type(i)]+=F[m*n+i];y[type(i)]+=B[t*n+i];}
   for(let i=0;i<4;i++)if(x[i])for(let j=0;j<4;j++)if(y[j])q[4*i+j]+=x[i]*y[j];
 }
 return Array.from({length:8},(_,s)=>q.reduce((a,v,k)=>a+((
    (k>>2)===3||!(s>>(k>>2)&1))&&((k&3)===3||s>>(k&3)&1)?v:0),0));
}
function expanded(R,mask){const out=[...R,0];for(let i=0;i<15;i++)if(mask>>(i<7?0:i<14?1:2)&1)out[15]|=1<<i;else out[i]|=1<<15;return out;}
const isPrime=n=>{if(n<2||!Number.isInteger(n)||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const base=[],limit=68442787;for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s))for(let t of [1,2]){const h=H(A[a],A[b],s,t);if(h<=limit)base.push([h,a,b,s,t]);}
base.sort((x,y)=>x[0]-y[0]);let mini=Infinity,minarg,prime=Infinity,prarg,controls=0,tested=0;
for(const [h,a,b,s,t] of base){if(h>Math.max(mini,prime))break;
 const R=rows(A[a],A[b],s,t), ext=extend15(R);if(ext[0]!==h||ext[7]!==h)throw Error('end case');tested++;
 for(let m=1;m<7;m++){const x=ext[m];if(x<mini){mini=x;minarg=[a,b,s,t,m]}if(x<prime&&isPrime(x/7)){prime=x;prarg=[a,b,s,t,m]}
  if(controls<12){if(whole(expanded(R,m))!==x)throw Error('independent extension');controls++;}
 }
}

if(tested!==44||mini!==69345269||prime!==69721183||controls!==12)throw Error('16-site extension gate');
const hits=base.filter(([h])=>isPrime(h/7));
if(!hits.length||hits[0][0]!==68442787||hits.some(x=>x[0]!==68442787))throw Error('15-site prime gate');
const witness=rows(A[0],A[0],1,1);
if(whole(witness)!==68442787||!isPrime(9777541))throw Error('explicit witness');
console.log({ tested, mini, witness, first:9777541, controls });
```
