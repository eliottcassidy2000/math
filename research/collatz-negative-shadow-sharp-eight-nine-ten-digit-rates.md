# Sharp 8-, 9-, and 10-digit adversarial rates for the negative inverse tree

The [nine-digit upper policy](https://github.com/eliottcassidy2000/math/blob/49eda4283f3d1a6a01c32f37106dd79e9a930901/research/collatz-negative-shadow-nine-digit-potential-nine-quarter-upper-bound.md) has an exact tradeoff with lookahead. In the game in which the inverse player sees k ternary digits and a fresh digit can take its worst value, the optimal asymptotic shortcut cost per odd inversion is:
```
k                    8          9          10
sharp rate         44/19       9/4        20/9
```
At 11 digits there is a faster uniform upper bound **11/5**, with at most **(11h+30)/5** shortcuts for h odd inversions starting at the named root −2. It works with delays at most eight. The exact 11-digit lower rate and actual growth exponent of the fixed integer root −2 are not asserted here.

## Exact game and certificates

Write N>0 for negative magnitude. An inverse packet costs a≥1 and maps N to (2^a N+1)/3, keeping a ternary unit. With p=3^k and q=p/3, an action fixes y mod q, and the next state is any of y,y+q,y+2q. Every such lift is possible from a compatible input digit: the derivative on the new degree of freedom is multiplication by 2^a mod 3.

For integer score d·a−n define the (unclipped) Bellman operator
```
T(V)(x) = min_a { d·a−n + max_{i=0,1,2} V(y+iq) }.
```
A potential V may be constructed by iterating max(0,T(V)) from zero, but the actual certificate checks an **unclipped** block equality on the whole board. The exact three identities were, respectively,
```
digits   (n,d)    T^h(V) = V+b      max span over the block
  8      (9,4)     (h,b)=(19,5)                44
  9      (11,5)    (h,b)=(4,1)                 59
 10      (11,5)    (h,b)=(9,1)                 64
```
Although checked with a≤24, these identities cover all larger delays too. At every state one unit-preserving action has a≤4: the two smallest parity-legal exponents, at most 4, cannot both give a multiple of 3 after inversion (their factors modulo 9 differ by 4). Thus if the current span is W, the best cheap action has score plus future potential at most 4d−n+max(V), whereas any omitted action is at least 25d−n+min(V); 21d>W in all three rows. Only the span on the *certified block* matters, not during the construction of V.

T is monotone and commutes with adding constants. Consequently T^(mh)(V)=V+mb, and bounding the terminal potential between its extreme values gives both the controller upper and the adversary lower within an additive constant at every block multiple. For other horizons the finitely many remainders contribute at most another constant. The raw cost rate is (n+b/h)/d. No longer delay, nonstationary controller, or extra memory of observed digits improves those rates *within this reveal game*. This adversary does not get to change the actual integer root −2, so the game lower bounds are not pointwise bounds on that integer tree.

For 11 digits use score 5a−11 and delays at most 8. The nonnegative fixed potential has maximum 44 and value 30 at state 2. Its verified inequality telescopes on every actual route taken by the selected policy, implying the stated (11h+30)/5 bound. In the [first-spill construction](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md), this replaces the upper coefficient 2+(3/2)/log₂(3/2) with 2+(7/5)/log₂(3/2) on an infinite progression at each sufficiently large rung. The negative-root height question remains open.

## Standalone integer replay

```js
function verify(k,n,d,C,seed,h,b,span,stats){
 const p=3**k,q=p/3,A=[1],S=Array.from({length:p},(_,i)=>i).filter(i=>i%3);
 for(let a=1;a<=C;a++)A.push(2*A.at(-1)%p);
 const Y=new Int32Array(S.length*C);Y.fill(-1);
 for(let i=0;i<S.length;i++)for(let a=S[i]%3===1?1:2;a<=C;a+=2){
  const y=(A[a]*S[i]+1)%p/3;
  if(!Number.isInteger(y))throw Error("legality");
  if(y%3)Y[i*C+a-1]=y;
 }
 const M=new Int32Array(q);
 function T(V,W,clip){
  for(let y=1;y<q;y++) M[y]=Math.max(V[y],V[y+q],V[y+2*q]);
  for(let i=0;i<S.length;i++){
   let z=1e9;
   for(let j=0;j<C;j++){const y=Y[i*C+j];if(y>=0)z=Math.min(z,d*(j+1)-n+M[y]);}
   if(z===1e9)throw Error("missing action");
   W[S[i]]=clip?Math.max(z,0):z;
  }
 }
 function extrema(V){
  let lo=Infinity,hi=-Infinity;for(const s of S){lo=Math.min(lo,V[s]);hi=Math.max(hi,V[s]);}return [lo,hi];
 }
 let V=new Int32Array(p),W=V.slice();
 for(let t=0;t<seed;t++){T(V,W,true);[V,W]=[W,V];}
 const base=V.slice();let maxSpan=0;
 for(let j=0;j<h;j++){
  const [lo,hi]=extrema(V);maxSpan=Math.max(maxSpan,hi-lo);
  T(V,W,false);[V,W]=[W,V];
 }
 if(stats){
  if(extrema(base)[1]!==stats[0]||base[2]!==stats[1]||
     !S.every(s=>V[s]<=base[s]))throw Error("upper");
 }else if(maxSpan!==span||d*(C+1-4)<=maxSpan||
          !S.every(s=>V[s]===base[s]+b))throw Error("exact rate");
 console.log({k,maxSpan,root2:base[2],verified:true});
}
verify(8,9,4,24,180,19,5,44);
verify(9,11,5,24,240,4,1,59);
verify(10,11,5,24,360,9,1,64);
verify(11,11,5,8,175,1,0,0,[44,30]);
```

## Archive transfer and limits

The archived [ternary exact-lookahead games](../05-knowledge/results/collatz_ternary_exact_lookahead_games_20261211.md) supply the named new-digit ambiguity, the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) warns against substituting a favorable lift, and the [guarded tape reset](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) distinguishes first synchronization from subsequent actual height. Here the block identity witnesses loss of ambiguity in *value*, not synchronization of exact integer paths.
