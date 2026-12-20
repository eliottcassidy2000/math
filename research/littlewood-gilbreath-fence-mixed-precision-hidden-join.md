# One extra binary digit sees the hidden weight-three fence join

The [named high-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) has a weight-three choice A={29,61,67} versus B={29,67,71}, with priors 1/3 and 2/3. The [exact parity law](https://github.com/eliottcassidy2000/math/blob/497a563c8ed842922038c1dd26046ac8a3cfab60/research/gauss-gilbreath-optimal-fence-parity-fourier-law.md) makes the entire pooled parity vector independent of this choice. [Integer-ledger collisions](https://github.com/eliottcassidy2000/math/blob/6c4d7784f62d62c71e38737d68a9a0ec1c083c7f/research/hardy-gilbreath-fence-inventory-hides-one-named-join.md) show that even perfect integer readout cannot make the choice uniquely recoverable. The following fills in the distinction between distributional visibility and exact recovery, at the first higher dyadic precision.

## An all-graph rule

In a connected undirected multigraph, select a uniform spanning tree and let Y be how many of its edges belong to a prescribed set. Let L be the reduced graph Laplacian and L_S the reduced Laplacian of the prescribed edges. Then L is positive definite and 0 ≤ L_S ≤ L. By weighted Kirchhoff,
`E(z^Y) = det(I + (z−1)L^(−1/2)L_S L^(−1/2)) = product_j (1−lambda_j+lambda_j z)`
with every lambda_j in [0,1]. This also works for positive base conductances, and the expression multiplies over independent Kruskal blocks. All finite roots are nonpositive real. Thus if an independent hidden switch adds exactly one to a pooled count, its two conditional laws modulo m differ for every m≥3: evaluate their generating functions at a primitive, nonreal mth root. Modulo 2 the laws are equal exactly when some factor has lambda_j=1/2. No such switch can be completely invisible modulo 4, even when every parity measurement fails.

For the span-200 chart, the non-weight-three contributions above weight two at each of 61 and 71 are constant, since the weight-ten choice changes neither. This gives the preceding rule directly. To use the rest of the parity vector as side information, first read the weight-ten choice from the parity at 17, then subtract all known high edits (apart from A or B). The seven active names at weight two are 37,41,47,53,61,67,71, with parity sum zero, so after lifting one of 61 or 71 to modulus 4, omit the other's parity. The remaining mixed group has order 4·2^5=128 and carries precisely the same information about the target as the full parity vector plus the added digit. Conditional A and B differ by opposite unit translations in the selected count; their other retained five coordinates agree.

In the replay below, C[u] counts (unnormalized) weight-two repair trees at mixed read u, N is their total, A and B are the corresponding translates. Then TV is sum |A[u]−B[u]|/(2N), and unequal-prior optimal success is sum max(A[u],2B[u])/(3N). These are different notions of visibility.

| Extra digit | TV with full parity | TV without parity side information | Optimal success with priors 1/3, 2/3 |
|---|---:|---:|---:|
| 61 count mod 4 | 15156341/8589934592 | same | 2/3 |
| 71 count mod 4 | 415806053072875/20528075604624408576 | 12166582794175/641502362644512768 | 2/3 |

All 128 mixed outcomes occur under each branch for each lift. In the 61 case the maximum likelihood ratio A/B is 28969475299106410815/28813444755753526271; in the 71 case it is 346426212969258395073/346399931794144681385. Both are strictly less than 2. In particular, even the stronger mod-four read of 61 changes the posterior on some outcomes but never changes the optimal decision. This table tests single-coordinate lifts at the two names actually altered by the choice; it makes no claim about mixed observations that lift another name.

These are exact facts about a finite CRT fence, not a gap estimate or a prime-run certificate. As a diagnostic for the [Granville-type random model](https://arxiv.org/abs/2612.17568), this shows why an exact cancellation in a binary projection is not by itself the lower bound on escape probabilities required by a nonlinear tower argument.

## Exact replay

Append to the [61-fence replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md). The signed reduced cofactors are now evaluated over Gaussian integers. Fourier inversion supplies exact integer counts without sampling or enumerating individual trees.

```js
const G=components(2).filter(V=>V.length>1).map(V=>[V.length,V.flatMap((a,i)=>V.flatMap((b,j)=>i<j&&D[a][b]===2?[[i,j,P.filter((_,k)=>A[a][k]!==A[b][k])]]:[]))]);
const L=[37,41,47,53,61,67,71];
const add=([a,b],[c,d])=>[a+c,b+d], sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], zero=([a,b])=>a===0n&&b===0n;
const div=([a,b],[c,d])=>{let N=c*c+d*d,u=a*c+b*d,v=b*c-a*d;if(!N||u%N||v%N)throw Error("not exact");return [u/N,v/N];};
const pow=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]];
function cof(n,E,read){
 const A=Array.from({length:n-1},()=>Array.from({length:n-1},()=>[0n,0n]));
 for(const [a,b,S] of E){const w=pow[S.reduce((s,p)=>s+(read[p]??0),0)&3];if(a<n-1)A[a][a]=add(A[a][a],w);if(b<n-1)A[b][b]=add(A[b][b],w);if(a<n-1&&b<n-1){A[a][b]=sub(A[a][b],w);A[b][a]=sub(A[b][a],w);}}
 let last=pow[0], s=pow[0];
 for(let k=0;k<n-2;k++){
  let i=k;while(i<n-1&&zero(A[i][k]))i++;if(i===n-1)return [0n,0n];if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=mul(s,pow[2]);}
  const x=A[k][k];for(let i=k+1;i<n-1;i++)for(let j=k+1;j<n-1;j++)A[i][j]=div(sub(mul(A[i][j],x),mul(A[i][k],A[k][j])),last);last=x;
 }return mul(s,A[n-2][n-2]);
}
const gcd=(a,b)=>b?gcd(b,a%b):a, abs=a=>a<0n?-a:a, frac=(a,b)=>{let g=gcd(abs(a),b);return [String(a/g),String(b/g)];};
const total=G.reduce((a,[n,E])=>a*cof(n,E,{})[0],1n);
for(const p of L){
 if(p!==61&&p!==71)continue;
 const q=p===61?71:61, B=L.filter(v=>v!==p&&v!==q);
 function v(t,k){const read=Object.fromEntries(B.map((p,j)=>[p,2*(t>>j&1)]));read[p]=k;return G.reduce((a,[n,E])=>mul(a,cof(n,E,read)),pow[0]);}
 const F=Array.from({length:128},(_,u)=>v(u>>2,u&3));
 let c=[], ratio=[0n,1n], tv=0n, best=0n, rare=0, counts=[0,0,0,0];
 for(let u=0;u<128;u++){
 let z=[0n,0n];for(let v=0;v<128;v++){let m=((-(u&3)*(v&3))+( ( ((u&v)>>2).toString(2).replace(/0/g,"").length&1)*2 ))&3;z=add(z,mul(F[v],pow[m]));}
 if(z[1]||z[0]<0n||z[0]%128n)throw Error("inverse");c.push(z[0]/128n);
 }
 if(c.reduce((a,b)=>a+b,0n)!==total)throw Error("total");
 for(let u=0;u<128;u++){
  const a=c[u],b=c[(u&~3)|(((u&3)+(p===61?1:3))&3)];
  tv+=abs(a-b);best+=a>2n*b?a:2n*b;if(a>2n*b)rare++;
  if(!b)counts[a?0:1]++;if(!a&&b)counts[2]++;if(a&&b&&a*ratio[1]>ratio[0]*b)ratio=[a,b];
 }
 const only=Array.from({length:4},(_,r)=>c.filter((_,u)=>(u&3)===r).reduce((a,b)=>a+b,0n));
 const single=Array.from({length:4},(_,r)=>[only[r],only[(r+(p===61?1:3))&3]]);
 const os=single.reduce((s,[a,b])=>s+abs(a-b),0n);
 console.log(JSON.stringify({p,tv:frac(tv,2n*total),best:frac(best,3n*total),rare,counts,ratio:frac(...ratio),singleTV:frac(os,2n*total)}));
}
```

## Why the signed difference still disappears modulo four

[Gauss's joint replay](https://github.com/eliottcassidy2000/math/blob/01ea038b71736624ca2ded6ef9692d73e7ed5cb2/research/gauss-gilbreath-paired-mod-four-invisible-join.md) and an independent 256-character check both show that simultaneously lifting 61 and 71 adds **zero** total variation beyond lifting 61. There is a sharper structural failure: the pooled signed difference X61−X71 modulo 4 **alone has identical distributions under both branches**, although the exact integer difference improves the guess.

It is enough to show that the two odd Fourier coefficients of the low difference vanish, since the high-branch shift in the difference is 2 modulo 4. In the full 24-chart, weight the labels 61 and 71 by i and −i, respectively, and the other two by 1. A swap's weight is the product of its two labels. In the quotient action on the three perfect matchings of the four labels, opposite swaps induce the same transposition. Their weight sums are 2, 0, 0: the swaps within each of the two selected pairs weigh 1 and 1, and the other two opposite pairs each weigh i and −i. Accordingly the signed Laplacian on the three-matchings module has only one active edge type, and there is a nonconstant zero mode. Lift this mode to the full permutation chart (functions of the image of one fixed matching), so the reduced signed Kirchhoff determinant is zero. More explicitly, subtract its mean to get a zero mode independent of the constant vector, which forces all principal cofactors to vanish. Conjugation proves the same for the other odd character. Independent other chart contributions cannot undo a zero Fourier coefficient.
