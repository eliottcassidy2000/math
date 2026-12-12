# The hidden triangle +2 phase survives all transitive widths

The previous balanced-phase test put a directed triangle on 0,1,2, made its three vertices beat 3, set 3→4, and made 4 beat the triangle. Two identical outside apex contacts mark the phase. Bit i=1 in a contact mask for a later apex means that apex beats i. Reverse exactly the interior triangle, keeping all other comparisons fixed. Now replace a chosen spectator by a transitive block of width w, with all of that spectator's old contacts.

## Two physical all-height pairs

- Masks (1,35), inflate vertex 3. Attain 6·4^w+38·3^w−23·2^w−19 and that count plus 2. Initial pairs: 73/75, 327/329, 1207/1209, 4227/4229.
- Masks (3,13), inflate vertex 4. Attain 77·2^w−33 and 77·2^w−31. Initial pairs: 121/123, 275/277, 583/585, 1199/1201. The lower strand is always divisible by 11 although its witness is strong, not an ordinal concatenation. The 11-factor is 7·2^w−3. For example w=4 gives a lower count 11·109 and the adjacent upper count 1201.

All four starting tournaments are strong (directed reachability in their seven-vertex row masks); replacing a vertex by any nonempty tournament preserves reachability, since the quotient is strong and every vertex of a substituted block is on the same external return. The phase change is physically the same triangle reversal at every width.

## Proof from the run profiles

Delete the vertices of the substituted block from a Hamilton path, keeping a slot at each of its maximal contiguous runs. Each resulting skeleton with j visits accepts exactly C_j(Q) fillings for an arbitrary substituted block Q, where C_j counts ordered covers by j nonempty paths. The total is sum_j c_j C_j(Q), with c_j counting skeletons. In a seven-vertex board, there are at most four visits: each exit-to-entry route between two visits uses distinct outside out- and in-neighbors, at least two outside vertices. Four exact readings at widths 1,2,3,4 therefore recover c_1,…,c_4 by triangular inversion since C_j(TT_w)=j! S(w,j), and there are no higher terms.

In the first pair the lower and upper profiles are (73,127,62,6) and (75,127,62,6). In the second they are (121,77,0,0) and (123,77,0,0). The second profile admits a direct visit cap of two: vertex 4 has sole in-neighbor 3 in both marked boards. There is no room for two separate return visits. Expanding the Stirling terms gives the stated exponentials. For a general tournament Q the second pair reads 77 P_2(Q)−33H(Q) and 77 P_2(Q)−31H(Q), where the two-slot path-cover count P_2 permits empty slots. So the difference is exactly 2H(Q) for any source block, and those outputs are themselves legal input blocks for another composition.

The replay enumerates all 2,048 pairs of apex masks, tests every possible spectator for each starting +2 pair, and finds 48 oriented mask-and-vertex choices with an all-width nonconstant center and constant gap. They give the two pairs above (including swaps of lower/upper). This builds indefinitely without touching the phase triangle, but does not place an arbitrary prescribed count.


```js
function H(E){const n=E.length,d=new Int32Array(n*(1<<n));for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&E[i]>>j&1)d[(s|1<<j)*n+j]+=d[s*n+i];return d.slice(((1<<n)-1)*n).reduce((a,b)=>a+b,0)}
function build(r,m,k,i=-1,w=1){const E=Array(7).fill(0);let arc=(i,j)=>E[i]|=1<<j;for(let i=0;i<3;i++){const j=(i+1)%3;if(r)arc(j,i);else arc(i,j);arc(i,3);arc(4,i)}arc(3,4);for(let i=0;i<5;i++)(m>>i&1)?arc(5,i):arc(i,5);for(let i=0;i<6;i++)(k>>i&1)?arc(6,i):arc(i,6);if(w===1)return E;const N=Array(6+w).fill(0),f=x=>x<7?x:i;for(let a=0;a<N.length;a++)for(let b=0;b<N.length;b++)if(f(a)===f(b)?a<b:E[f(a)]>>f(b)&1)N[a]|=1<<b;return N}
const hits=[];for(let m=0;m<32;m++)for(let k=0;k<64;k++){const a=H(build(0,m,k)),b=H(build(1,m,k)),q=a-b;if(Math.abs(q)!==2)continue;for(let i=0;i<7;i++){let A=[a],B=[b];for(let w=2;w<=4;w++){let x=H(build(0,m,k,i,w)),y=H(build(1,m,k,i,w));if(x-y!==q)break;A.push(x);B.push(y);}if(A.length===4&&A[0]!==A[3])hits.push({m,k,i,A,B});}}
console.log({size:hits.length,hits});
```
