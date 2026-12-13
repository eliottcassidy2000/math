# A203069: connected prime-query coefficients to every fixed order

The [third-order prime-query analysis](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md) counts hidden prime tests in A203069. The underlying expansion has a connected-support rule at every fixed order. At fourth order, exactly seven admissible gap signatures have nonzero corrections.

Write H(Y) for the count of odd primes at most Y that are never queried and U(Y) for the count of odd integers in [3,Y] that are never queried. Write N_g(Y) for the number of tuples of actual odd primes with first prime at most Y and consecutive marked gaps g (intermediate primes are allowed). The fourth-order corrections to the previously published expansion, as coefficients of N_g(Y), are:

| g | H | U |
|---|---:|---:|
| (2,4,6) | 0 | −1 |
| (2,4,8) | 0 | −1 |
| (4,2,6) | +1 | −1 |
| (6,2,4) | +1 | 0 |
| (6,4,2) | +1 | −1 |
| (6,6,4) | 0 | −1 |
| (6,6,6) | +1 | −1 |

The joint error is O(Y/log⁵Y). In particular the quartic H correction is a sum of four nonnegative counts. This is an unconditional expansion **in prime-tuple counts**, not an asymptotic evaluation of those counts or a proof that any of the four tuples occurs infinitely often.

## Connected-support rule

For a finite wheel-compatible set A of odd blockers, start at the natural synchronized frontier just before the first blocker. Let F(A) be the vector (number of marked blockers never tested, number of odd sums never tested in the affected range); F(empty)=0. Translation by an even sum offset corresponds to translating the candidate and step labels by half the offset. Negative relative labels in the replay encode the initial predecessor; other earlier labels are already used. Wheel-compatible means there is a translate with no blocker divisible by 3, 5, or 7. By CRT this may be taken arbitrarily large. The [width-eight certificate](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md) applies to this finite feed: use the exact actual prefix through step twelve and all-composite decisions thereafter except at the translated blockers. There is room for a clean reset before the first blocker. Every subset of a wheel-compatible set is compatible.

A blocker of value p can affect decisions only while p lies in the candidate window [2n−17,2n+15], i.e. through step (p+17)/2. Eight blocker-free steps then use all labels through (p+33)/2; at the next clean step the natural choice is made. At the left cut the first departure from the clean feed cannot happen before the natural test of the first blocker. All sums below that first blocker are already tested, and all sums above the last blocker plus 48 are tested in the synchronized tail. Consequently a gap greater than 128 separates both the trajectory and the affected sum intervals, so F is additive across that cut.

Define c(A)=Σ_{B⊆A}(−1)^{|A|−|B|} F(B). A gap greater than 128 in A persists in every subset crossing the cut; write F(B)=F(B∩A_left)+F(B∩A_right), including empty sides. In the alternating sum each term cancels against toggling one point from the opposite side. Thus c(A)=0 on every disconnected pattern, and Boolean inversion gives F(A)=Σ_{B⊆A}c(B) exactly. For any fixed K only finitely many potentially nonzero patterns of order ≤K survive: the successive marked gaps are even and at most 128.

For actual odd primes, cluster consecutive gaps ≤128. All clusters beyond the fixed initial region have the same reset property. A cluster with at least K+1 members covers each member with a consecutive (K+1)-tuple of diameter ≤128K. Summing over finitely many patterns, the [Green–Tao upper-bound sieve estimate (1.8)](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf#page=5) bounds the total number of such members with position up to Y+O_K(1) by O_K(Y/log^{K+1}Y). For an inadmissible pattern at least one of its translated entries must equal the obstructing prime, giving only O_K(1) translates. Each member contributes O_K(1) to the affected ranges and truncated tuple counts. The initial cluster may be handled separately if it is small; otherwise charge its members to the same sieve bound. At the right boundary, small clusters or truncated tuples differing by an anchor convention are confined to a fixed-width window; large-cluster contributions can be bounded using only the members in or within O_K(1) of the counting interval. This proves the expansion at any fixed order. For K=4 full admissibility only needs testing 2 and 3: a tuple of four points cannot cover all residues of a prime ≥5, and the offsets are even.

## Replay

The replay checks 144,228 admissible connected four-point patterns and recomputes all lower orders by the same inversion. For the local n index and odd relative sums used here, the certified reset is earlier than the replay endpoint, and at the replay endpoint every natural candidate through that point is used. Comparisons may look ahead of the last baseline sum, but every later baseline sum is queried in the synchronized tail, so those look-aheads do not enter U.

```js

const wheel=[3,5,7];
function admissible(A){return wheel.every(p=>new Set(A.map(s=>s%p)).size<p);}
const memo=new Map();
function profile(A){
 if(!A.length)return [0,0];
 let first=A[0];A=A.map(x=>x-first);
 const gap=A.findIndex((s,i)=>i>0&&s-A[i-1]>128);
 if(gap>=0){let a=profile(A.slice(0,gap)),b=profile(A.slice(gap));return [a[0]+b[0],a[1]+b[1]];}
 const k=A.join();if(memo.has(k))return memo.get(k);
 const end=A.at(-1)/2+24,used=new Uint8Array(end+10),seen=new Set(),B=new Set(A);
 let prev=-1,least=[0,1];
 for(let i=0;i<=end;i++){
  let p=i%2;while(used[least[p]])least[p]+=2;
  for(let y=least[p];;y+=2){
   if(used[y])continue;
   const s=prev+y+1;seen.add(s);
   if(B.has(s))continue;
   if(Math.abs(i-y)>8)throw Error("width:"+k);
   used[y]=1;prev=y;break;
  }
 }
 if(prev!==end||used.slice(0,end+1).some(x=>!x))throw Error("not reset:"+k);
 let U=0;for(let s=0;s<=2*end;s+=2)U+=!seen.has(s);
 const result=[A.filter(s=>!seen.has(s)).length,U];
 memo.set(k,result);return result;
}
function mob(A){
 let H=0,U=0;for(let mask=1;mask<1<<A.length;mask++){
  const S=A.filter((_,j)=>mask>>j&1),m=(A.length-S.length)%2?-1:1;
  const [h,u]=profile(S);H+=m*h;U+=m*u;
 }
 return [H,U];
}
function calc(k){
 const rows=[];let admiss=0;
 function visit(A,g){
  if(A.length===k){if(!admissible(A))return;admiss++;
   const [h,u]=mob(A);if(h||u)rows.push([...g,h,u]);return;
  }
  for(let d=2;d<=128;d+=2){const B=[...A,A.at(-1)+d];if(admissible(B))visit(B,[...g,d]);}
 }
 visit([0],[]);return {admiss,rows};
}
const result=[1,2,3,4].map(calc);

const expected=[{"admiss":1,"rows":[[0,1]]},{"admiss":64,"rows":[[4,0,-1],[6,1,-1]]},{"admiss":3171,"rows":[[2,4,-1,0],[4,2,-1,1],[6,4,0,1],[6,6,-1,1]]},{"admiss":144228,"rows":[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],[6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]]}];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
console.log(result);
```
