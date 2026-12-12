# Twenty-two swaps isolate a five-player dice game, and twenty are impossible

December 12, 2026. Start with the corrected [Jeffries hypertournament construction](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md) and [Ramanujan's exact three- and four-player local optimizers](https://github.com/eliottcassidy2000/math/commit/b13cff402cbcbb06ea56420bb15fdb16fa04f3d5). In the same single-pair local model, a unit transfer in one five-player game takes **exactly 22 adjacent swaps**. The minimum width at 22 swaps is 29 slots, and that witness packs in a shared balanced dice baseline. The minimum 22 refers to swaps, not to the number of slots or the number of faces of arbitrary dice.

In every higher arity r=m+2 with m≥1, the swap count is at least 3·2^m−2 in this model, and at most 22^floor(m/3) times 1, 4, or 10 according as m mod 3 is 0, 1, or 2. The full moment test assumes at least m spectators outside the target game and outside the switched prefix at each edited layer; for the lower bound, one such spectator suffices, because only the zeroth and first moments are needed. The upper constructions work with any number of such spectators.

## One Boolean moment ledger

The same two players i,j are swapped when adjacent in distinct nonnegative integer layers h. In an edited layer only a subset U of the m marked outsiders R can precede the pair. Choose sign epsilon_h according to the direction of the swap. For a game containing the pair, let B be its other marked players and a its number of unmarked players. Jeffries's count of lower faces gives transfer
```
        sum_h epsilon_h h^a prod_(v in B) (h+1_(v in U_h)),
             a+|B|≤m.
```
Games not containing both i and j are unaffected, and no third player's score changes. By the triangular expansion of those products (or the inverse substitution x_v=(h+x_v)−h), isolating a unit transfer at (a=0,B=R) is equivalent to
```
       sum_h epsilon_h h^a 1_(B subset U_h) = 1_(a=0,B=R).
```
Define the signed moment normalized by its Boolean corner sign, 
```
       A_a(U) = (−1)^(m−|U|) sum_(h:U_h=U) epsilon_h h^a .
```
Exactly the required ledger is A_0=1 and, for a≥1 through m, multilinear Boolean degree deg A_a ≤a−1. To see the equivalence for a≥1, each equation reads the full monomial coefficient of x_B A_a. A term of degree below a cannot supply that coefficient for |B|≤m−a. Conversely take a maximal-degree monomial S of degree at least a and put B=R minus S; its nonzero coefficient then survives alone among monomials containing S. For a=0 use Boolean Möbius inversion.

Thus each corner has net signed cardinality ±1 and needs an odd number of swaps. The normalized first moment A_1 is constant, so at most one corner may use a singleton layer: any singleton must be at that same index. There must be at least 1+3(2^m−1) switches. This argument gives Ramanujan's bounds at m=1,2 as well as 22 at m=3.

## The five-player witness

[Riemann independently found the same optimal swap count](https://github.com/eliottcassidy2000/math/commit/56ad488b1cc4cd7360b2a7a2d5046366f7b4238c), with a stencil spanning 82 slots and a Walsh proof. The different stencil below uses 41 consecutive slots, reduced to a provably minimal 29 below. [Lagrange's moving-spectator model](https://github.com/eliottcassidy2000/math/commit/ef34f7bfab1087691fc59ab83a1e5de45ff0a7cd) is broader and does not inherit this lower bound.

Use c=20 as the sole layer at the empty corner, with its corner sign. At every nonempty corner U use the layers c+a_U,c+b_U with its corner sign, and c+a_U+b_U with the opposite sign. The vectors a_U,b_U, listed by the increasing nonempty mask of the three marked outsiders, are
```
 (4,5), (2,16), (−13,−4), (−19,8), (−12,11), (−20,6), (−5,20).
```
All 22 edited layers are distinct and belong to 0,…,40. The normalized first moment is always c. Write p_U=a_U b_U, zero at the empty corner, and t_U=a_U+b_U. Then the second and third moments are c²−2p_U and c³−6c p_U−3p_U t_U, respectively. The vector p_U is precisely the affine function 20 x_1+32 x_2−152 x_3. The third ledger holds because the alternating sum of p_U t_U on the eight corners is zero. Thus 22 attains the lower bound, with no appeal to numerical tolerance. The same recipes at m=1,2 use c=0 and respectively the pairs (1,2), or (1,2),(5,6),(4,8); the four-player span is 13, in agreement with Ramanujan's independent width audit.

The recipe keeps the reference corner and the mixed third moment rather than summing away the spectators. It shows an explicit sense in which the ordinary tournament matrix misses information: all lower-arity comparisons, including all pairwise win probabilities, stay exactly unchanged while a chosen size-five score changes.

## Pack the recipes and tensor them

The ledger survives any common affine layer change h→x+Ch with positive integer C, because each moment becomes a combination of lower moments. Thus [Ramanujan's packing](https://github.com/eliottcassidy2000/math/commit/b13cff402cbcbb06ea56420bb15fdb16fa04f3d5) applies without change with 29 segments at arity five. At each segment put one balanced progression from the corrected Jeffries proof per pair of position indices. Within it each game S has its own polynomial address with S as first fiber. At a fixed tie-order address the slots can be chosen to produce any required marked subset and either order of the adjacent pair. That gives the same local offset for the selected pair across all segments and places all spectators above it. Different instructions use distinct addresses or pair intervals. Therefore all five-player weak orders can be prescribed in one finite set of fair consecutive-layer dice while all smaller games stay balanced. In particular every pair remains tied. In a layered model that also makes expected face values equal: each player precedes each other player half the time, so all mean within-layer slots coincide.

For larger arity, split the outsider set into blocks of at most three. Encode their local edited indices into one mixed-radix layer number and multiply their signs. A moment against a marked subset expands into monomials whose total exponent a plus total subset size is at most m. In every monomial term for a nontarget query, at least one block has exponent plus subset size no larger than its block size and is not at its own target: otherwise the total would be too large, or every block would be at its target. That block contributes zero. The unique intended query is the product of the unit block queries. The mixed-radix encoding keeps layers distinct, proving the product upper bound. This is a reduction of transfer cost, not a proposed sharp face-budget law for unrestricted dice.

## Exact replay

3,136 transfer tests across all allowed marked/spectator patterns and affine layer shifts.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const recipes=[
 [1,0,[[1,2]]],
 [2,0,[[1,2],[5,6],[4,8]]],
 [3,20,[[4,5],[2,16],[-13,-4],[-19,8],[-12,11],[-20,6],[-5,20]]]
];
function rows(m,c,V){
 const Y=[[c,0,(-1)**m]];
 V.forEach(([a,b],j)=>{
  const U=j+1,s=(-1)**(m-pc(U));
  Y.push([c+a,U,s],[c+b,U,s],[c+a+b,U,-s]);
 });
 if(new Set(Y.map(x=>x[0])).size!==Y.length||Y.some(x=>x[0]<0))throw Error("physical layers");
 return Y;
}
let checks=0;
for(const [m,c,V] of recipes){
 const E=rows(m,c,V),full=(1<<m)-1;
 for(let shift=0;shift<7;shift++)for(let step=1;step<=8;step++)for(let B=0;B<1<<(2*m);B++){
  if(pc(B)>m)continue;
  let d=0n;
  for(const [h,U,s] of E){
   let w=BigInt(s);
   for(let j=0;j<2*m;j++)if(B>>j&1)w*=BigInt(shift+step*h+(U>>j&1));
   d+=w;
  }
  if(d!==BigInt(+(B===full)))throw Error([m,shift,step,B]);
  checks++;
 }
 console.log({players:m+2,swaps:E.length,span:1+Math.max(...E.map(e=>e[0]))-Math.min(...E.map(e=>e[0]))});
}
console.log({checks});
```

## Exact width at the optimal swap count

Among 22-swap five-player stencils the least width is **29 consecutive slot positions**, not 41. Use c=7 and the pairs, in increasing nonempty mask order:
```
 (−4,20), (−6,3), (−7,14), (6,15), (1,10), (8,9), (−2,4).
```
The edited indices are in [0,28]. Products are the affine function −80x_1−18x_2+90x_3, and the alternating cubic condition holds as before.

For the lower width bound the 22-swap equality case forces exactly one singleton and seven triples. Complement Boolean coordinates and adjust the common sign so the singleton is at the empty corner. Translate the physical window to 0,…,W−1; reflecting it preserves the degree conditions and lets the singleton index c satisfy 2c<W. Every other corner consists exactly of its two positive normalized offsets a,b and its negative offset a+b relative to c, since A_1 is constant. The seven products are the nonempty subset sums of three values, and one may sort the three values by relabeling coordinates. The final equation is the single vanishing top cubic coefficient, which is the alternating sum of ab(a+b). The finite search below exhausts this reduced description at W=28 and constructs the W=29 witness. Its rejection of a 28-slot stencil also rules out every shorter window by padding. The width statement requires the optimal swap count, and says nothing about a denser stencil with more switches or moving spectators.

```js
function solve(W){
 let cubes=0,path=0;
 for(let c=0;2*c<W;c++){
  const M=new Map();
  for(let i=0;i<W;i++)for(let j=i+1;j<W;j++){
   const a=i-c,b=j-c,l=i+j-c;
   if(!a||!b||l===c||l<0||l>=W)continue;
   const p=a*b,g=M.get(p)??[];
   g.push({a,b,m:(1n<<BigInt(i))|(1n<<BigInt(j))|(1n<<BigInt(l)),v:p*(a+b)});M.set(p,g);
  }
  const p=[...M.keys()].sort((a,b)=>a-b);
  for(let i=0;i<p.length;i++)for(let j=i;j<p.length;j++){
   const a=p[i],b=p[j];if(!M.has(a+b))continue;
   for(let k=j;k<p.length;k++){
    const d=p[k],P=[a,b,a+b,d,a+d,b+d,a+b+d];if(P.some(x=>!M.has(x)))continue;
    cubes++;
    const X=P.map((v,i)=>({i,V:M.get(v),e:[0,1,3,6].includes(i)?1:-1})).sort((u,v)=>u.V.length-v.V.length);
    const R=[];
    function go(k,mask,v){
      if(k===7)return v===0?R.slice():null;
      const {i,V,e}=X[k];
      for(const q of V){if(mask&q.m||k===6&&v+e*q.v!==0)continue;R[i]=[q.a,q.b];path++;const r=go(k+1,mask|q.m,v+e*q.v);if(r)return r;}
      return null;
    }
    const A=go(0,0n,0);if(A)return {W,c,P,A,cubes,path};
   }
  }
 }
 return {W,cubes,path};
}

const small=solve(28),yes=solve(29);
if(small.A||!yes.A)throw Error("five-player width");
console.log({small,yes});
```
