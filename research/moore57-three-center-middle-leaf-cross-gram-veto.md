# Moore-57: the three-center tree with middle leaves fails

**Conditional marked-support obstruction.** No component consisting of the center path A–B–C with k≥1 leaves at A, l≥1 at B and m≥1 at C survives the exact balanced-mark compression test. This includes a spanning component. Combined with [the middle-leaf-free exclusion](https://github.com/eliottcassidy2000/math/blob/9886bb5ec50026633c529648e05c68e3fea3c3c1/research/littlewood-moore57-subdivided-double-star-cross-gram-veto.md), it rules out every tree component having precisely three nonleaf vertices. It does not exclude an induced three-center tree inside a larger component, and does not rule out a degree-57 Moore graph.

## Integer marked data

Orient the tree edge correlations positive. As in the [sibling leakage reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/bb05d0590b409037e742e4355131c0b4a6fb8e5c/abstract-concepts/moore57-double-star-leaf-budget-and-small-tree-veto.md), siblings have identical leakage, and individual leaves with different parents have two exceptional routes whose signed magnitudes must cancel. Thus every leaf correlation has the same magnitude. The [diameter-four two-carry result](https://github.com/eliottcassidy2000/math/blob/89241c25558d1ffd8a0766f2a04982c2ceedb/research/heraclitus_moore57_spanning_tree_two_carries_and_spanning_double_star_veto.md) makes the leaf and center edge numerators a,x,y (each over seven) members of {1,3,5}. In order x labels AB and y labels BC.

Use signs s for an A-leaf to B, v for a B-leaf to C, w for an A-leaf to C, and z for A to C. The reverse cross-leaf-center signs are −s,−v,−w, because opposite leaf comparisons cancel. The two center routes modulo 7 give
```
x+(k−l)as+yz = 0,       y+(l−m)av+xz = 0.
```
Put g=49−a², η=49−x², ξ=49−y², D=kg+η, E=mg+ξ, F=lg+η+ξ. The leakage Gram in the two bipartition blocks, scaled by 49, has coordinates
```
L = [[D,H,U], [H,E,V], [lU,lV,lg]]
R = [[F,kP,mQ], [P,kg,0], [Q,0,mg]]
```
Here the bases are (A,C,average of B leaves) and (B,sum of A leaves,sum of C leaves). These are coordinate matrices in nonorthonormal bases; the underlying Gram operators remain self-adjoint. Each sibling-difference space lies in the Gram kernel. On the component, the remaining block commutation equations can therefore be compressed exactly. External support components have separate leakage target blocks and do not enter these equations.

The five off-diagonal pairings H,U,V,P,Q are actual local scaled sign covariances, for numerator pairs (x,y),(a,x),(a,y),(a,x),(a,y). For a pair (p,q) the scaled covariance h obeys
```
−(7−p)(7−q) ≤ h ≤ 49−7|p−q|−pq,    h+pq ≡ 7 (mod 14).
```
The interval is the intersection-size range for two disagreement sets against the same mark. For the congruence there is exactly one two-mixed route, the common neighbor. All others are clean or a single odd numerator over seven. Including the clean direct pair gives 55 terms other than that route, whose contribution to seven times the total has odd parity. This yields the displayed congruence from the zero off-diagonal of the full route sum.

## Two block tests

On the first block the compression, in the same basis and before scaling, is
```
[[0,z,−s], [z,0,v], [−ls,lv,r]]
```
where r is the signed average of the middle-leaf clean row sums. Thus lr=l(l−1)−4j for an integer j between 0 and binom(l,2). The within-block commutator gives three linear equations in H,U,V for each lr. A useful elimination is
```
(lr)(sU+vV) = (D−E)(l−1).
```
Use the two explicit entries to recover H and to test the remaining equation, all over the integers after multiplying by l.

The cross compression, scaled by seven, is
```
M = [[x,ka,−7mw], [y,7kw,ma], [la,7S,7T]]
```
where S and T are sums of clean signs between the middle leaves and the two outside leaf groups. The requirement is LM=MR. The top two rows of its first column solve uniquely for P and Q (determinant a²+49 before the obvious k,m factors). The first row of its other columns solves for S and T since U≠0 modulo 7. Their magnitude and parity must match sums of kl and ml signs. Then check all nine entries of LM=MR. No PSD, spectral extremum, or unmarked optimality guess is needed after this exact gate.

The ordered range k≥m, l≥1, k+l+m≤54 gives **122,520 → 5,874 → 12 → 2 → 0** at the successive stages in the replay. In both final intermediate profiles the leaf sizes are (k,l,m)=(12,13,12), with (a,x,y)=(5,1,1). They fail the full cross block. For example with w=−1 the first row of the middle column was enforced by construction, but its C-row is left −36,264 versus right −24,168. This example is an integer block inconsistency, not a graph construction.

```js
const vals=[1,3,5],pm=[-1,1];
function Hs(x,y){const lo=-(7-x)*(7-y),hi=49-7*Math.abs(x-y)-x*y,A=[];for(let h=lo;h<=hi;h++)if((h+x*y)%7===0)A.push(h);return A;}
function inside(x,y,h){return Number.isInteger(h)&&(h+x*y)%7===0&&h>=-(7-x)*(7-y)&&h<=49-7*Math.abs(x-y)-x*y;}
function match(A,M,B){
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){let x=0,y=0;for(let v=0;v<3;v++){x+=A[i][v]*M[v][j];y+=M[i][v]*B[v][j];}if(x!==y)return false;}
 return true;
}

const out=[];let seen=[0,0,0,0,0], leftBy={};const shape=new Set;
for(let l=1;l<=52;l++)for(let m=1;2*m+l<=54;m++)for(let k=m;k+m+l<=54;k++)
for(const a of vals)for(const x of vals)for(const y of vals)
for(const s of pm)for(const v of pm)for(const z of pm)for(const w of pm){
 if((x+(k-l)*a*s+y*z)%7||(y+(l-m)*a*v+x*z)%7)continue;
 seen[0]++;
 const g=49-a*a,eta=49-x*x,xi=49-y*y,D=k*g+eta,E=m*g+xi,F=l*g+eta+xi;
 for(const U of Hs(a,x))for(const V of Hs(a,y)){
  if((U+a*x-7)%14||(V+a*y-7)%14||z*(D-E)+l*(v*U+s*V))continue;
  const J=s*U+v*V,lr0=l*(l-1);
  for(let lr of J?[(D-E)*(l-1)/J]:D===E||l===1?Array.from({length:lr0/2+1},(_,i)=>lr0-4*i):[]){
   if(!Number.isInteger(lr)||Math.abs(lr)>lr0||(lr0-lr)%4)continue;
   const nh=v*(l*s*(D-l*g)-lr*U+l*z*V);if(nh%l)continue;const H=nh/l;
   if(!inside(x,y,H)||(H+x*y-7)%14||l*(v*(E-l*g)-s*H-z*U)+lr*V)continue;
   seen[1]++;leftBy[l]=(leftBy[l]??0)+1;
   const f1=D*x+H*y+l*U*a-F*x,f2=H*x+E*y+l*V*a-F*y;
   const P=(a*f1+7*w*f2)/(k*(a*a+49)),Q=(-7*w*f1+a*f2)/(m*(a*a+49));
   if(!inside(a,x,P)||!inside(a,y,Q)||(P+a*x-7)%14||(Q+a*y-7)%14)continue;
   seen[2]++;
   const S=(k*P*x+k*k*g*a-D*k*a-H*7*k*w)/(7*U);
   const T=(m*Q*x-7*m*m*g*w+D*7*m*w-H*m*a)/(7*U);
   if(!Number.isInteger(S)||Math.abs(S)>k*l||(k*l-S)%2||!Number.isInteger(T)||Math.abs(T)>m*l||(m*l-T)%2)continue;
   seen[3]++;
   const L=[[D,H,U],[H,E,V],[l*U,l*V,l*g]],R=[[F,k*P,m*Q],[P,k*g,0],[Q,0,m*g]],
         M=[[x,k*a,-7*m*w],[y,7*k*w,m*a],[l*a,7*S,7*T]];
   if(!match(L,M,R))continue;
   seen[4]++;shape.add([k,l,m].join());out.push([k,l,m,a,x,y,s,v,z,w,H,U,V,P,Q,S,T,lr]);
  }
 }
}
if(String(seen)!=='122520,5874,12,2,0'||out.length)throw Error(JSON.stringify({seen,out}));

```
