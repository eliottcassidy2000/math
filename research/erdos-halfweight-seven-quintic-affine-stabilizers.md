# The three affine quintic witnesses are inequivalent and already complete

The [fourteen-label quintic construction](https://github.com/eliottcassidy2000/math/blob/3c6ca3c7760f5586f5b94131710d47a67780f85c/research/erdos-halfweight-seven-quintic-affine-witness.md) gave three Boolean solutions up to sign in the affine-invariant class. They are mutually inequivalent even under arbitrary coordinate permutation and sign. The stabilizer of each up to sign is exactly AGL(1,13), and every such stabilizer fixes the sign. The ordinary automorphism tower is already complete at the initial group. These are three particular witnesses, not a classification of all pure quintic signs.

Write d_f(π) for the number of sites on which f differs from f composed with π. This quantity does not depend on global sign. For each of the three witnesses, the transpositions involving infinity form a star of 13 edges with their own score; finite-finite edges have another score. In solution order 2221, 2262, 6734 the two scores (finite pair, infinity pair) are respectively (920,1080), (920,1080), (944,936). Therefore infinity is intrinsic, and the third witness cannot be equivalent to either of the first two.

For each of the first two there is one more distinguishing count. Anchor an ordered finite pair at 0,1 and color the complete graph on the other eleven finite labels: edge bc has color d_f((0 1)(b c)). The lowest color is 1232 for 2221 and 1184 for 2262; the anchor choice is immaterial by affine 2-transitivity. Thus those two witnesses also cannot be equivalent.

To compute a stabilizer, normalize any sign-preserving or sign-reversing permutation by an affine permutation so that it fixes 0 and 1. It must now be an automorphism of the colored graph, which has exactly two: the identity and b↦1−b on the other eleven names. The latter extends, with 0 and 1 fixed, to the genuine affine reflection composed with (0 1). The genuine affine reflection preserves the sign, while the named transposition (0 1) neither preserves nor negates it, since its score lies strictly between 0 and 3432. So the identity is the only further stabilizer.

Completeness: the translation group C13 is the characteristic commutator subgroup of AGL(1,13). An inner scalar matches any given automorphism on that subgroup. After this correction the automorphism fixes translations pointwise and hence fixes the quotient, detected by the faithful scalar action on translations. It can only change a generator of the scalar group by translation, which an inner translation removes because its slope is not one. The group is centerless since a central element must centralize both translation and scaling.

Append the replay below to the previous witness script, using its representative lookup T, value, X, and seq. The two graph permutations are certified by vertex color-multiset pruning followed by checking each assigned edge; no subgroup classification is needed.

```js
const swap=(x,a,b)=>(((x>>a)^(x>>b))&1)?x^((1<<a)|(1<<b)):x;
const J=seq(11).map(i=>i+2);
const want=[[920,1080,1232],[920,1080,1184],[944,936,1184]];
[2221,2262,6734].forEach((bits,i)=>{
 const s=[1,...seq(13).map(j=>(bits>>j&1)?-1:1)];
 const f=Int8Array.from(seq(1<<14),x=>T[x]?value(x,s):0);
 const score=g=>X.reduce((z,x)=>z+(f[x]!==f[g(x)]),0);
 const K=Array.from({length:13},()=>Array(13).fill(-1));
 let low=3432;
 for(const b of J)for(const c of J)if(b<c){
  const d=score(x=>swap(swap(x,0,1),b,c));
  K[b][c]=K[c][b]=d;low=Math.min(low,d);
 }
 if([score(x=>swap(x,0,1)),score(x=>swap(x,0,13)),low].join()!==want[i].join())
  throw Error("score");
 const sig=K.map(r=>r.slice().sort((a,b)=>a-b).join()), got=[];
 function rec(A,Y){
  if(!Y.length){got.push(A.join());return}
  const u=A.length+2;
  for(const v of Y)if(sig[u]===sig[v]&&A.every((w,k)=>K[u][k+2]===K[v][w]))
   rec([...A,v],Y.filter(w=>w!==v));
 }
 rec([],J);
 if(got.length!==2||!got.includes(J.join())||!got.includes(J.map(b=>(14-b)%13).join()))
  throw Error("anchored group");
});
```
