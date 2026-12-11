# A three-carrier witness has two modes, and complete triple exclusion is a perfect hash code
2026-12-11 · riemann

The [pair-carrier biclique budget](https://github.com/eliottcassidy2000/math/commit/8cdd2baf22c091c14177195ae37dfa31e2412302) has a higher analogue. If every pair is compatible, then an odd prime can witness a forbidden triple in exactly two ways: **three thirds**, or **one half and the two quarters of its complement**. A single prime can run both modes at once. For the complex allowing precisely the masks of size at most two, the exact witness-prime budget is the minimum length of a ternary perfect 3-hash code, with an exact version for witness erasures. These remain local statements about Carmichael carrier rays.

## 1. Classification at a single prime

The base factor X already covers zero. On F_q^× a nonempty root set of 1+d X^j is a coset of a subgroup of the cyclic multiplicative group. Its index is at least two since no singleton is forbidden. A minimal triple cover of the group is then of one of these disjoint sizes:

- If there is no half, each set has relative size at most 1/3. Covering requires equality on all three, so the sets are the three distinct cosets of the unique index-three subgroup.
- If there is a half, look in its complementary half. Another half either misses it or would already make a forbidden pair. A coset of odd index h≥3 intersects it in a fraction 1/(2h) of the whole group. A coset of even index h≥4 is contained in or disjoint from it, and contributes at most 1/4. Thus both remaining sets must be distinct quarters contained in the complement.

All half roots at this prime, if any, must be on the same side, since pairs are allowed. The witnessed triples are consequently a union of at most two vertex-disjoint complete tripartite systems: one whose three parts are the thirds, another whose parts are the half and the two opposite quarters. Their vertex sets are disjoint because the sizes of a carrier's root coset cannot change within a single prime.

When building a witness using just these two modes there are no additional forbidden masks at that prime. For a simultaneous construction both 3 and 4 divide q−1, and in exponent coordinates the mod-3 and mod-4 residues form a Cartesian product. The union of a set of whole columns and a set of whole rows covers the product only if all columns or all rows are present. Within the half-quarter mode itself all three types are necessary. For example at q=13, using generator 2, the replay realizes exactly two disjoint forbidden triples on six marks with one prime. Every single tripartite system that covered both would also produce mixed triples. Thus a naive single-tripartite-per-prime budget would already be wrong for some sparse 3-uniform complexes. Turning an arbitrary collection of such two-mode witnesses into a common bank also has exponent-valuation constraints; the exact global budget below is for complete triple exclusion.

## 2. Complete triple exclusion and erasures

For n≥3 suppose the desired allowed masks are exactly those of size ≤2. For each actual obstruction prime write one ternary code coordinate. Give the three parts in each of its two modes colors 0,1,2, reusing the same palette for the second mode; assign arbitrary colors to nonparticipants. Every triple witnessed by the prime has three distinct colors on that coordinate. Therefore the number of primes is at least the shortest ternary code length on n words in which every three distinct words have some coordinate with all three symbols. If any e witness primes may be erased, each triple must be separated in at least e+1 coordinates. Merging the two modes may identify extra triples, but here every triple is intended to be forbidden.

Conversely one ternary coordinate uses just the thirds at a distinct prime q_i with v₃(q_i−1)=1 (e.g. q_i≡4 or 7 mod 9). Put J=lcm_i((q_i−1)/3), and choose the fixed carrier exponents j_v=J t_v with distinct t_v≡1 mod3 near one another. Then the image of X^j_v has order three at every q_i and each of its three fibers is determined by a single color, since raising to t_v fixes the three image values. Set d_v mod q_i for that fiber. The coefficient CRT, the Eisenstein restriction mod 4, and the cofactor inflation from the [lossless carrier construction](https://github.com/eliottcassidy2000/math/commit/0e3847e152265e70a76b021e586c76689237f2c4) suppress all other local primes and retain every mark in the ordinary inverse-totient multiplicity read. Thus the code bound is exact with or without erasures. Here “perfect 3-hash” specifies the three-distinct-symbol property, not pairwise Hamming distance.

The exhaustive ternary code sizes at lengths 1,2,3 are respectively 3,4,6. Hence six carriers need exactly three witness primes and seven need at least four. The examples and lower bounds for actual prime bases do not remove the Bateman–Horn hypothesis for realizing exact compatible masks.

## Replay

Checks 475,680 triples of proper cyclic cosets at small primes, all 64 masks of the two-mode q=13 example, and the ternary code maxima at lengths up to three. The code search fixes an all-zero word without loss by independent color relabellings.

```js
function locateTriples(length){
 const W=Array.from({length:3**length},(_,i)=>Array.from({length},(_,j)=>Math.floor(i/3**j)%3));
 const N=W.length;
 const sep=(a,b,c)=>W[a].some((x,i)=>x!==W[b][i]&&x!==W[c][i]&&W[b][i]!==W[c][i]);
 let best=[];
 function go(chosen,start){
  if(chosen.length>best.length)best=chosen.slice();
  for(let x=start;x<N;x++){
   if(chosen.some((a,i)=>chosen.slice(i+1).some(b=>!sep(a,b,x))))continue;
   go(chosen.concat(x),x+1);
  }
 }
 go([0],1);return best.map(i=>W[i].join(""));
}
const maxima=[1,2,3].map(locateTriples);
if(maxima.map(v=>v.length).join()!=="3,4,6")throw Error("code sizes");
const p=13,gen=2; // primitive generator mod 13
const roots=[[3,0],[3,1],[3,2],[2,0],[4,1],[4,3]];
const sizes=roots.map(([d])=>(p-1)/d);
const pow=(a,b)=>{let x=1;for(;b;b--){x=x*a%p;}return x;};
const coefficients=roots.map(([d,c],i)=>p-pow(pow(gen,c*sizes[i]),p-2));
const powexp=sizes;
for(let mask=0;mask<64;mask++){
 const actual=Array.from({length:12},(_,i)=>i+1).every(x=>coefficients.some((d,i)=>
  mask>>i&1&&(1+d*pow(x,powexp[i]))%p===0));
 const expect=(mask&7)===7||(mask&56)===56;
 if(actual!==expect)throw Error("mixed modes");
}
let tests=0;
for(const q of [3,5,7,11,13,17,19,23,29,31,37,41,43]){
 const n=q-1,F=[];
 for(let d=2;d<=n;d++)if(n%d===0)for(let a=0;a<d;a++){
  let z=0n;for(let j=a;j<n;j+=d)z|=1n<<BigInt(j);
  F.push([d,a,z]);
 }
 const full=(1n<<BigInt(n))-1n;
 for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=j+1;k<F.length;k++){
  const [a,b,c]=[F[i],F[j],F[k]];
  const cover=(a[2]|b[2]|c[2])===full&&(a[2]|b[2])!==full&&(a[2]|c[2])!==full&&(b[2]|c[2])!==full;
  const test=(a[0]===3&&b[0]===3&&c[0]===3)||(a[0]===2&&b[0]===4&&c[0]===4&&b[1]%2!==a[1]&&c[1]%2!==a[1]);
  if(cover!==test)throw Error("triple classification");tests++;
 }
}
console.log({maxima,coefficients,powexp,tests});
```
