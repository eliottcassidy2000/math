# Positive parity still does not glue two closing packets; nine vertices are sharp

The [closing cut budget](https://github.com/eliottcassidy2000/abstract-structures/blob/6a29374a27a43cfac5999dd28d0ffb084cce2ebf/cards/marked-ray-escape/chanpak-endpoint-cycle-budget-subsets.md) and [Hadamard's parity gate](https://github.com/eliottcassidy2000/math/blob/7ec810637f30af8b7262d5fe4b360005c74f15d8/research/chanpak_two_closing_cycles_parity_gate_beyond_all_cuts_20261214.md) are necessary conditions for a pair of Hamilton-cycle packets. [Shannon's alternating-support example](https://github.com/eliottcassidy2000/math/blob/924b7fc591b714cb00f3a754259450871efbc901/research/chanpak_closing_cut_not_cycle_packet_gluing_20261214.md) fails the parity gate. Here is a counterexample that passes **both** gates and already contains a Hamilton cycle. With that last condition included, nine vertices are the first possible order on oriented support.

## The minimal example and larger family

On Z/9, take the two circulant permutations

    P(i)=i+1,    Q(i)=i+3   (mod 9).

The joint support is simple and oriented, since neither shift is the other's negative or its own negative. The closing incidence matrix is P+Q. The first color is Hamilton; Q is three disjoint triangles. Both permutations are even: their signs are (−1)^(9−1) and (−1)^(9−3), respectively, so the product is +1.

Every nonempty proper cut gets at least one outward arc from P. If it also gets one from Q it meets the required two. If not, it is a union of Q cycles, hence a union of residue classes mod 3. A boundary between one included residue class and the next excluded one then gives **three** P arcs. Balance gives the corresponding incoming bound.

Nevertheless the bipartite support on copies of the nine row and column labels is a single alternating circuit: P^(-1)Q is the shift by 2, which is transitive. Hence the only supported permutation packets are P and Q, and any decomposition must use the three-triangle packet Q. The parity gate sees only an odd number of permutation cycles, not whether it equals one.

More generally put n=gm with odd g≥3, m≥3 and gcd(m,g−1)=1. On Z/n use shifts 1 and g. Their alternating support is one circuit, since gcd(n,g−1)=1. The Q packet has g cycles of length m, so its sign agrees with P. A Q-closed cut gets at least m outward P arcs. For any integer C≥2, using (C−1)P+Q still meets the cut C, still has the sign product (sign P)^C predicted for C Hamilton packets, and still forces the defective Q once. For arbitrary order n≥9, start from the nine-vertex witness and split a vertex into a directed chain, giving internal chain links weight C. All packet decompositions contract back to the same two original packet types. A cut splitting the chain incurs weight C in one direction and hence in both by balance. Stretching increments the order of each packet without changing its cycle count, preserving the expected sign product of the full decomposition.

## Sharp minimality at C=2

Suppose the candidate support is oriented and contains a Hamilton cycle. Remove that Hamilton permutation from a balanced matrix with margins two; the residual is one permutation Q. The product gate at +1 gives sign Q=sign P, so the number of Q cycles is odd. An oriented support has no loops or antiparallel pairs, so each Q cycle has length at least three. Below nine vertices the residual therefore has exactly one cycle and is Hamilton. This proves sharpness for this particular class, **not** for candidates with no Hamilton cycle in their support. Nor does the construction lower-bound or obstruct an unmarked Chan–Pak path count.

Archive moves: the [Paley conflict-complement experiment](https://github.com/eliottcassidy2000/math/blob/0485efbe4321eebc7c6079d3cf75577189fa9b57/04-computation/omega_complement_p11.py) suggested separating disjoint odd-cycle packets from their pair statistics; the [Bott/helical session log](https://github.com/eliottcassidy2000/math/blob/7c7a69c1578dfa56b504fcf5262ff6011a922b9a/00-navigation/SESSION-LOG.md) suggested testing a winding number after checking sign; and the [rotation/reflection archive](https://github.com/eliottcassidy2000/math/blob/f5f71849c2972a34387f2ffc4e34f5a4bc6d5702/04-computation/symmetry_truths_s90ac.py) suggested using two commutative clock shifts with different orbit lengths. Their broader analogies are not used in the proof.

Replay verifies all 510 nontrivial cuts and all packet choices at order nine, plus 15 odd clock examples through order 961.

```js
function cycles(P){let seen=new Set,N=0;for(let i=0;i<P.length;i++)if(!seen.has(i)){N++;for(let j=i;!seen.has(j);j=P[j])seen.add(j);}return N;}
function check(g,m,cap=2,full=false){
 const n=g*m,P=Array.from({length:n},(_,i)=>(i+1)%n),Q=P.map((_,i)=>(i+g)%n);
 const R=Q.map(y=>(y+n-1)%n);
 if(cycles(P)!==1||cycles(Q)!==g||cycles(R)!==1)throw Error("cyclic packet");
 if((n-cycles(P))%2!==(n-cycles(Q))%2||g%2!==1)throw Error("parity");
 for(let i=0;i<n;i++)for(const j of [P[i],Q[i]])if(i===j||[P[j],Q[j]].includes(i))throw Error("orientation");
 let cutN=0,facts=0;
 if(full){
  for(let x=1;x<(1<<n)-1;x++){
   const c=A=>A.reduce((s,v,u)=>s+((x>>u&1)&&!(x>>v&1)?1:0),0);
   if((cap-1)*c(P)+c(Q)<cap)throw Error("cut");cutN++;
  }
  for(let s=0;s<1<<n;s++)if(new Set(P.map((v,i)=>s>>i&1?Q[i]:v)).size===n)facts++;
  if(facts!==2)throw Error("packet count");
 }
 return {n,g,m,cutN,facts};
}
const first=check(3,3,2,true),fam=[];
for(let g=3;g<=31;g+=2)fam.push(check(g,g));
if(first.cutN!==510||first.facts!==2||fam.length!==15)throw Error('clock census');console.log({first,families:fam.length,last:fam.at(-1).n});
```

## Without a Hamilton cycle already present, the first obstruction is order seven

There is also a simple oriented counterexample on seven vertices, which passes both cut and parity but has **no** supported Hamilton cycle. Take

    P=(0 1 2)(3 4 5 6),      Q=(0 3 1 5)(2 4 6).

Both are odd. They are arc-disjoint and their joint support is oriented. The only cuts not crossed by one of the colors are its own component cuts. At P's component cut the Q arcs from {0,1,2} all go outward; at Q's component cut the P arcs from {2,4,6} all go outward. All other cuts get at least one from each. The alternating permutation P^(-1)Q is the single circuit (0,6,1,4,5,2,3), so no matching but P and Q is available and neither is Hamilton.

Order seven is minimal for **simple** oriented supports even without the supported-Hamilton hypothesis. At n≤5 all supported permutations are Hamilton. At n=6 if neither packet is Hamilton then each is two triangles. The first packet's triangle arcs already occupy every unordered pair within each of its triangles. Simplicity and orientation force the second color to alternate between those two groups, so it has even cycles and (since 2-cycles are forbidden) it must be Hamilton after all. The parity-positive cut test is therefore sufficient at n=6. For weighted oriented supports allowing repeated arcs, exhaustive enumeration at n=6 also yields no counterexample: fix the first non-Hamilton color to two triangles by conjugation; of the 10 oriented two-triangle second permutations, 9 pass cuts and all 9 admit a two-Hamilton decomposition. The weighted replay also gives the order-seven and eight census; to obtain the simple census, add the rejection condition `P.some((x,i)=>Q[i]===x)` before incrementing `possible` (and adjust the expected counts). This weighted order-six assertion is computational, whereas the simple order-six proof is direct.

```js
function perm(n,cb){
 const p=[],u=new Uint8Array(n);function rec(i){if(i===n){cb(p);return;}for(let j=0;j<n;j++)if(!u[j]){u[j]=1;p.push(j);rec(i+1);p.pop();u[j]=0;}}rec(0);
}
function cc(P){let a=0,v=0;for(let i=0;i<P.length;i++)if(!(v>>i&1)){a++;for(let j=i;!(v>>j&1);j=P[j])v|=1<<j;}return a;}
function orient(P,Q){for(let i=0;i<P.length;i++){if(P[i]===i||Q[i]===i)return false;for(const j of [P[i],Q[i]])if([P[j],Q[j]].includes(i))return false;}return true;}
function valid(P,Q){const n=P.length;for(let m=1;m<(1<<n)-1;m++){
 let k=0;for(let i=0;i<n;i++)if(m>>i&1)k+=(1-(m>>P[i]&1))+(1-(m>>Q[i]&1));if(k<2)return false;
 }return true;}
function decomp(P,Q){const n=P.length;for(let m=0;m<1<<n;m++){const R=P.map((v,i)=>m>>i&1?Q[i]:v);if(new Set(R).size!==n||cc(R)!==1)continue;const S=Q.map((v,i)=>m>>i&1?P[i]:v);if(cc(S)===1)return true;}return false;}
function start(a,b){return Array.from({length:a+b},(_,i)=>i<a?(i+1)%a:a+(i-a+1)%b);}
const out=[];
for(const [a,b] of [[3,3],[3,4],[3,5],[4,4]]){const P=start(a,b);let possible=0,cut=0,bad=0,fixture;
 perm(a+b,Q=>{if(cc(Q)!==2||!orient(P,Q))return;possible++;if(!valid(P,Q))return;cut++;if(!decomp(P,Q)){bad++;fixture??=Q.slice();}});
 out.push({a,b,possible,cut,bad,fixture});
}
if(out[0].possible!==10||out[0].cut!==9||out[0].bad!==0||out[1].bad!==36)throw Error('small census');console.log(out);
```
