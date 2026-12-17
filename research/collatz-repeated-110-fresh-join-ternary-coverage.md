# Later rising Collatz blocks open new ternary classes for small fresh joins

Let B=8^k m, m>0 and m≡1 mod 8, and start the positive shortcut map at B−5. Inspect fresh positive inverse branches that join its first k blocks 110, use at most L inversions, and start below B−5. This is a before-drop receipt on this family, not a descent proof.

At seven reverse steps, the first block admits B≡45 mod81. Adding the second opens the disjoint class **B≡4 mod9**. The latter uses the same inverse word 0011111 at the first rising point of the second block, where the output is 27B/16−7. The inverse yields (8B−41)/9, strictly smaller than B−5 for B>4. The first inverse is even and the actual incoming edge is odd. For B=85983232 the smaller source is 76429535, the marked source is 85983227, and the common point is 145096697; their lengths are seven and four. This is an exact class valid for every sufficiently large member, not statistical evidence.

Here are asymptotic densities in m along m≡1 mod8. Assume k≥12, so every potentially relevant block at these horizons occurs before the end of the rising portion. Counts are residues at the stated power of three; denominators need not be minimal.

| L | Modulus | Only first block | All first k blocks |
|---:|---:|---:|---:|
| 7 | 3^4 | 1 | 10 |
| 16 | 3^13 | 42,930 | 285,444 |
| 20 | 3^17 | 3,949,965 | 24,131,115 |
| 25 | 3^22 | 999,450,252 | 6,088,358,682 |

Thus at horizon 25 the all-block coverage is about 19.4%, versus about 3.18% for the first block. The uncovered residues at these horizons do not assert anything about longer inverse words or later non-110 landings.

## Exact cylinder compiler

Index blocks by j≥0 and their first two points by r=1,2. A landing is (3^s/2^t) B−z with s=2j+r, t=3j+r, and z=7 or 10. Completed blocks offer no fresh edge: their output is −5 mod 3 and their incoming edge is even, so no alternative odd inverse exists. At r=1,2 the fresh first inverse is even. After ell inversions with h odd steps, the prospective source is
```
 (2^ell 3^s / (2^t 3^h)) B + C/3^h .
```
Start C=−z. Even inverse doubles C; odd inverse replaces it by 2C−3^h and increases h. Integrality at the last inverse implies integrality at each earlier inverse (subsequent multipliers of 2 are units at 3), and the parity labeling is then automatic. Put g=3^min(h,s). Require g|C; otherwise the whole branch fails. If h>s, one residue B modulo 3^(h−s) survives, computed by inverting 2^ell. All these residue cylinders refer to the same B, so union them using a single least-significant-trit trie.

The existing [stable shadow floor](https://github.com/eliottcassidy2000/math/blob/a0fd52b8f3a23db292c383d41d673a1db241ecc2/research/collatz-ascent-all-phase-stable-shadow-coefficient-floors.md) rules out smaller sources with h≤v3(landing+z), in particular h≤s. With a mandatory even first inversion, h≤L−1, so only 2j+r<L−1 matters. To determine asymptotic coverage, keep a valid cylinder when the coefficient of B is less than one, or equal to one with intercept below −5; all other cylinders give at most finitely many small B. This omits no positive-density class. The DFS may discard a prefix if the coefficient would still exceed one even after filling every remaining step with odd inversions. For fixed k, m→B maps m≡1 mod8 onto the classes modulo each power of three uniformly.

The earlier [first-block audit](https://github.com/eliottcassidy2000/math/blob/15222cdf0a0d74f9ca697be4fd517768fb5c9539/research/collatz-early-join-exact-coverage-and-positive-reference-obstruction.md) concentrated on the initial rows, including a different conditional count. The [common Pell exponent test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-common-exponent-sharp-prime-ceiling.md) motivates retaining one numerical address across several clocks; the [clock slit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clock-seam-slit-versus-split-erasure.md) separates an address loss from a failed completion; the [raw Mondrian lift](https://github.com/eliottcassidy2000/math/blob/8d07a0ab792ba3fc59f75a208ad07fe524199eb1/research/mondrian-24-sharp-named-contact-one-bit-survival.md) is an exact comparison where an observer can certify the target without identifying the input. Here the analogous distinction is a branch certifying one join for a whole progression, not certifying that all surviving classes have a join.

```js
function replay(L) {
 const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));
 const T=Array.from({length:2*L+4},(_,i)=>2n**BigInt(i));
 const mod=(v,q)=>(v%q+q)%q;
 function inv(a,q){let [x,y,b,c]=[q,a,0n,1n];while(y){let d=x/y;[x,y]=[y,x-d*y];[b,c]=[c,b-d*c]}return mod(b,q);}
 function trie(){const root={};let max=0;
   return {add(n,k){max=Math.max(max,k);let c=root;for(let j=0;j<k;j++){if(c.hit)return;const d=n%3;n=Math.floor(n/3);c=c[d]??={};}c.hit=true;},
     count(){let n=0;function go(c,d){if(c.hit){n+=3**(max-d);return;}for(let i=0;i<3;i++)if(c[i])go(c[i],d+1);}go(root,0);return [n,max];}};
 }
 const first=trie(),all=trie(),hits=[];
 for(let j=0;j*2+2<L;j++)for(let r of [1,2]){
  const s=2*j+r,t=3*j+r,z=r===1?7n:10n;
  const I=Array.from({length:L+1},(_,ell)=>Array.from({length:L+1},(_,h)=>h>s?inv(T[ell]%P[h-s],P[h-s]):0n));
  function go(ell,h,C,W){
   const g=P[Math.min(h,s)],m=L-ell;
   if(C%g||h+m<=s)return;
   const A=T[ell]*P[s],D=T[t]*P[h];
   if(A*T[m]>D*P[m])return;
   if(h>s&&(A<D||A===D&&C< -5n*P[h])){
    const k=h-s,R=Number(mod(-C/g*T[t]*I[ell][h],P[k]));
    all.add(R,k);if(!j)first.add(R,k);
    if(L<=7)hits.push([j,r,W,R,k]);
   }
   if(m){go(ell+1,h,2n*C,W+"0");go(ell+1,h+1,2n*C-P[h],W+"1");}
  }
  go(1,0,-2n*z,"0");
 }
 return [first.count(),all.count(),hits];
}
const stats=[[7,[[1,4],[10,4]]],[16,[[42930,13],[285444,13]]],[20,[[3949965,17],[24131115,17]]],[25,[[999450252,22],[6088358682,22]]]];
for(const [L,e] of stats)if(JSON.stringify(replay(L).slice(0,2))!==JSON.stringify(e))throw Error("density "+L);
if(JSON.stringify(replay(7)[2])!==JSON.stringify([[0,1,"0011111",45,4],[1,1,"0011111",4,2]]))throw Error("seven-step witness");
```
