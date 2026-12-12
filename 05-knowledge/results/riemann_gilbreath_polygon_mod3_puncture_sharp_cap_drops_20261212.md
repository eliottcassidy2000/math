# The polygon gate splits modulo 3: one puncture or a true wrapped cycle

2026-12-12. In the normalized prime half-gap array, cap M with 3 not dividing M forces row two down to M−2 (row zero is the raw word). The next loss lies in the two-letter rails and the polygon C_M. The overlooked distinction is **whether a wrap is legal modulo 3**. For M≡1 mod 3, no polygon wrap survives, and the only remaining top value has an exact one-puncture classification. This gives an O(log M) cutoff, not a large wheel scan. For M≡2 the polygon can wrap; a full residue scan gives sharp height cutoffs at the two tested caps 8 and 11.

Here an admissible normalized gap word has marked offsets twice its partial sums, starting with zero: for every prime at least one residue is unoccupied. A genuine prime block whose primes exceed the moduli being tested must pass those tests. An admissible word need not occur in the primes.

## From maximum propagation to the two gates

Write K=M−2. For prime blocks above 3, a pair of consecutive raw gaps both congruent to the same nonzero residue modulo 3 is impossible: the three marked sites would fill that wheel. In row two a value M−1 would require a raw triple (a,b,c) with one adjacent equality and the other adjacent difference M−1. Thus the equal labels would be either two 1s or two Ms, impossible since 3 does not divide M. Row two has cap K.

Suppose an apex at depth at least two has value K. At each capped row in its cone, a K forces its immediate parents to be 0 and K. Propagate backwards through the cone: once a full child row is in {0,K} and contains a K, follow the connected parent row to either side using those same differences. All parent entries are in {0,K} as well. At row two this shows that its row-one ancestor must be congruent modulo K and contain two labels separated by K. Row one has cap M−1=K+1, so its only possibilities are {0,K} or {1,M−1}.

- In {0,K}, the raw word is likewise congruent modulo K. As it has two distinct labels, these are either {1,M−1} or {2,M}.
- In {1,M−1}, consecutive raw labels are neighbors on the cycle C_M. A top K requires its wrap edge {1,M} to be used: without a wrap, row one is constantly 1 and row two constantly zero.

## If M≡1: the exact puncture and a logarithmic cutoff

On the polygon, the wrap labels 1 and M are both 1 modulo 3, so the wrap is forbidden. On the rail {2,M}, the residues are the two nonzero ones, and the wheel forces them to alternate; row one is then constantly K. That rail cannot yield K after depth one. On {1,M−1}, all M−1 gaps contribute zero to the mod-3 walk, so there is at most one 1 in the entire block. There must be a 1 for the apex to be nonzero. Thus every remaining word has form

    g^a, 1, g^b,           g=M−1,

where g^a means a successive copies of g. Its first row, divided by K, has a one at each bond incident to the puncture. Since the later values are binary, Pascal's addition rule gives the apex divided by K as binomial(a+b,a) modulo 2, including a zero flank. Equivalently the apex is K exactly when a and b have disjoint binary supports: expand (1+x)^(a+b) over F₂ to see the no-carry test.

Here is the complete arithmetic part. At an odd prime p dividing g the marked residues lie in two classes. At any odd prime p not dividing g, multiply partial sums by the inverse of g. The two lists of residues are

    [0,a]  and  [a+g^(-1), a+g^(-1)+b]          modulo p.

Test whether their union fills the circle; at 2 the original doubled offsets are automatically admissible. Let p_0 be the least odd prime not dividing g. Necessarily a,b<=p_0−2. Consequently the **sharp admissibility cutoff depth** for losing K is the maximum a+b+1 over the finitely many (a,b) satisfying that bound, the binary no-carry test, and the two-interval tests for odd primes up to a+b+2. At this depth and beyond, every admissible apex is <=M−3; at the preceding depth a maximizing puncture gives a witness. For genuine prime blocks one may assume all primes exceed 2p_0, which covers all moduli needed for the decisive finite test.

One has

    p_0−2 <= cutoff <= 2^(floor(log2(p_0−2))+1) <= 2(p_0−2).

For the lower bound take one flank of length p_0−3 and the other empty: at primes below p_0 there are at most two residue classes, and at larger primes there are too few sites to cover the circle. For the upper bound no carry makes a+b the bitwise OR of a and b, bounded by the next power of two minus one. Since g is divisible by every odd prime below p_0, Chebyshev's bound gives p_0=O(log(2M)). Along odd primorial values of g, p_0 is comparable to log M, so logarithmic order in the cap cannot be improved uniformly by residue admissibility.

Examples of exact cutoff depths: M=7 gives **3**, M=10 gives **4**, M=13 gives **4**. Witnesses one depth earlier are (1,6,6), (9,9,1,9), and (12,1,12,12), respectively. In all three cases p_0=5. These replace long wheel cutoffs for losing this particular top height, not for becoming binary.

## If M≡2: sharp wrap tests at caps 8 and 11

Here either of the two-letter rails would use one constant nonzero residue modulo 3, even when it changes label. Thus neither can contribute two or more gaps. The polygon wrap can occur, and row two divided by K is the XOR difference of the wrap indicator on consecutive raw bonds. The top apex is therefore exactly the parity of its Pascal read. The finite replay below evaluates the full integer apex instead.

| cap M | wheel used to bound the polygon paths | gap count tested at the cutoff | fully admissible polygon words | words attaining K |
|---:|---|---:|---:|---:|
| 8 | 3,5,7,11 | 34 | 22 | 2 |
| 8 | 3,5,7,11 | 35 | 6 | 0 |
| 11 | 3,5,7,11,13 | 65 | 28 | 18 |
| 11 | 3,5,7,11,13 | 66 | 12 | 0 |

Thus the exact cutoff depths for this height are **34** for cap 8 and **65** for cap 11, with explicit admissible witnesses at depths 33 and 64 printed by the replay. For real prime blocks whose primes exceed 67, those cutoffs certify caps 5 and 8 respectively. Once the cutoff row is bounded, the bound persists under differences. Sharpness is only for residue admissibility; no claim is made that the extremal words are observed consecutive primes.

The replay's state is (wheel residue, most recent gap label). An allowed edge advances by the next gap label and never lands on a nonunit. A finite longest-path table on this wheel prunes paths unable to reach the requested depth; the baseline polygon maxima are 59 and 162. For the remaining primes up through the number of marked sites, record the visited partial-sum residues and discard a walk as soon as any such prime is exhausted. Higher primes have too many residues to fail. The final word counts quotient possible duplicate wheel origins, not reversals.

Archive connections:
- [Lonely Runner cycle bipartiteness](https://github.com/eliottcassidy2000/math/commit/530ab82208831a28a5d986f333ba98510893e653) suggested checking which cycle seam a discrete arithmetic constraint actually removes; here the relevant split is modulo 3, not bipartiteness.
- [Pollock pair prime powers and binomial Pell valuation](https://github.com/eliottcassidy2000/math/commit/8d98853e5f5c58df35e6356adf9dada4045d647d) suggested keeping the binomial read and the local prime constraints separate before taking their intersection.
- [Fixed +2 tournament gap-word certificates](https://github.com/eliottcassidy2000/math/commit/d58b632c604c5ab5de891a37e9f638898d2fff60) suggested filtering a colored word language structurally before the exact count, rather than enumerating ambient words of the same size.

```js
function gateData(M,wheel){
 const W=wheel.reduce((x,p)=>x*p,1), U=Array.from({length:W},(_,s)=>wheel.every(p=>s%p!==0));
 const tr={cycle:Array.from({length:M+1},(_,i)=>[i===1?M:i-1,i===M?1:i+1]),a:Array.from({length:M+1},()=>[1,M-1]),b:Array.from({length:M+1},()=>[2,M])};
 const result=[];
 for(const K of Object.keys(tr)){
  const T=tr[K],L=K==="cycle"?Array.from({length:M},(_,i)=>i+1):T[0];
  const memo=new Int16Array(W*(M+1)).fill(-1),vis=new Uint8Array(memo.length);
  function F(s,i){const a=s*(M+1)+i;if(memo[a]>=0)return memo[a];if(vis[a])return 10000;vis[a]=1;
   let best=0;for(const j of T[i]){const t=(s+j)%W;if(U[t])best=Math.max(best,1+F(t,j));}vis[a]=0;return memo[a]=best;
  }
  let best=0,starts=[];for(let s=1;s<W;++s)if(U[s])for(const i of L){const t=(s+i)%W;if(!U[t])continue;const b=1+F(t,i);if(b>best){best=b;starts=[];}if(b===best)starts.push([s,i]);}
  result.push({type:K,best,number:starts.length,memo,L,T,W,U});
 }
 return result;
}
function topAdmissible(M,wheel,lengths){
 const G=gateData(M,wheel),C=G[0],ret=[];
 const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d!==0);
 const apex=A=>{A=A.slice();for(;A.length>1;)A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));return A[0];};
 for(const length of lengths){
  const P=Array.from({length:length},(_,i)=>i+2).filter(p=>p>2&&prime(p)&&!wheel.includes(p));
  const all=P.map(p=>(1n<<BigInt(p))-1n);let tree=0,leaf=0,fail=0,word=null;const W=new Set(),F=new Set();
  for(const {T,memo,L,U,W:mod,best} of G){if(length>best)continue;
   const prefix=[];
   function dfs(x,i,s,mask,depth){
    ++tree;
    prefix[depth-1]=i;
    if(depth===length){const z=prefix.slice(0,depth);++leaf;W.add(z.join(","));if(apex(z)===M-2){++fail;F.add(z.join(","));if(!word)word=z;}return;}
    for(const j of T[i]){
     const y=(x+j)%mod, v=s+j;
     if(!U[y]||memo[y*(M+1)+j]<length-depth-1)continue;
     const masks=mask.map((u,h)=>u|(1n<<BigInt(v%P[h])));
     if(masks.some((u,h)=>u===all[h]))continue;
     dfs(y,j,v,masks,depth+1);
    }
   }
   for(let x=1;x<mod;++x)if(U[x])for(const i of L){const y=(x+i)%mod;if(!U[y]||memo[y*(M+1)+i]<length-1)continue;
    dfs(y,i,i,P.map(p=>1n|(1n<<BigInt(i%p))),1);
   }
  }
  ret.push({length,tree,leaf,fail,words:W.size,failWords:F.size,word});
 }
 return ret;
}
function puncture(M){
 const g=M-1, prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
 let p=3;while(!prime(p)||g%p===0)p+=2;
 let best=0,w=[];
 for(let a=0;a<=p-2;++a)for(let b=0;b<=p-2;++b){if(a&b)continue;
  const S=Array.from({length:a+1},(_,i)=>i*g).concat(Array.from({length:b+1},(_,j)=>(a+j)*g+1));
  if(Array.from({length:S.length-1},(_,i)=>i+2).some(q=>q%2&&prime(q)&&new Set(S.map(x=>x%q)).size===q))continue;
  const n=a+b+1;if(n>best){best=n;w=[];}if(n===best)w.push([a,b]);
 }
 return {p,best,w};
}
for(const M of [7,10,13])console.log(M,puncture(M));
for(const [M,P,L] of [[8,[3,5,7,11],[34,35]],[11,[3,5,7,11,13],[65,66]]])
  console.log(M,topAdmissible(M,P,L));
```
