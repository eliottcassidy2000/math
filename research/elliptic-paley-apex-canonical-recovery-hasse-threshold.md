# Hasse separates the elliptic apex from its tournament shadows

[Gauss's trefoil twist example](https://github.com/eliottcassidy2000/math/blob/2363aca1edb471604acc233df0e6c85d7e3e2e4f/research/gauss-marked-projection-double-mondrian-and-trefoil-trace.md) shows that adjacency power traces, reachability topology and automorphism towers can all miss the sign of elliptic Frobenius. There is a stronger positive reconstruction theorem for the full oriented tournament, and its smallest exceptional case is a literal four-vertex collision.

Let p≡3 mod4 be prime, p≥7, and let f be a monic squarefree cubic in F_p[x] having no F_p root. Start with the Paley tournament on F_p and adjoin an apex A, with A→x iff the quadratic character χ(f(x))=+1. Then:

**A is the unique vertex whose deletion leaves a regular tournament.** Thus even after forgetting every vertex name, the full oriented tournament canonically identifies A and recovers
[
a_p=p-2d^+(A).
]
It does not need an externally supplied comparison at x=0. In contrast, at p=3, the two cubics f=x³+x²+2 and g=x³+2x²+1 have respective traces +1,−1, and their *entire unmarked tournaments are isomorphic*. The isomorphism exchanges vertex 0 with the apex and fixes 1,2. Both cubics are rootless and squarefree over F_3.

## Proof by an elliptic quartic

Put m=(p−1)/2. Each base vertex originally has m outgoing arrows. If deleting a base vertex v instead of A leaves a regular tournament, then for each other base vertex w its added arc to A must have exactly the same direction as its old arc to v. Equivalently v and A have the same orientations to every w≠v. In signs,
[
χ(f(w))=χ(w-v)\qquad(w≠v).
]
Thus the quartic (x−v)f(x) has a square value at every one of the p−1 points x≠v and a simple zero at v. The smooth projective curve
[
Y^2=(X-v)f(X)
]
is genus one since the quartic is squarefree (f has no rational root and is squarefree). Since its leading coefficient is 1 it has two rational points at infinity. Its point count would be 2(p−1)+1+2=2p+1. Hasse gives p≤2√p, impossible for p≥7 (indeed p>4). So no competing deletion is possible. The apex itself leaves the regular Paley base, proving uniqueness. For p=3 the bound permits the counterexample.

For f and the conjugate cubic g(x)=−f(−x), the map x→−x pairs their boards by converse, and their elliptic traces are opposites. The traces are nonzero because f has no rational roots and p is odd: the curve has odd point count, so the trace is odd. Hence for every p≡3 mod4, p≥7, the coarse converse-insensitive records lose a sign that the full oriented tournament retains. At p=3 they can lose it even when the unmarked oriented graph is supplied. At p=5, −1 is square, so this quadratic-residue comparison is undirected rather than a Paley tournament; one must not silently transport the construction across that different prime.

## The roots-and-ties boundary

If f has r>0 rational roots, break the r incident apex ties arbitrarily. For a competing deletion v that is not a root, the quartic proof would give 2p−r+1 rational points, hence p−r≤2√p. For v a root, write f=(x−v)g, with g monic squarefree quadratic. The twin condition implies χ(g(w))=1 away from all r roots, forcing its quadratic character sum at least p−r−1, contradicting the exact sum −1 for p≥5. (The quadratic character-sum identity follows by completing the square and counting a difference of squares.) Therefore for p≡3 mod4, p≥11, even arbitrary tie orientations cannot obscure the apex. At p=7, only completely split cubics can be exceptional. In that case the 35 possible root triples split by their actual tournament structure: 21 transitive triples have exactly two ambiguous choices among eight tie assignments, and 14 cyclic triples have exactly one. Thus 56 of 280 marked root/tie presentations have a second regular deletion, always unique. Recovery of the numerical trace in the root/tie model still needs the zero-character information; apex uniqueness alone cannot recover arbitrary tie signs.

## Replay the small exceptions

```js
function perms(S){return S.length?S.flatMap((x,i)=>perms(S.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];}
function board(a,c){return Array.from({length:4},(_,x)=>Array.from({length:4},(_,y)=>
 x===y?0:x===3?+((y*y*y+a*y*y+c)%3===1):y===3?+((x*x*x+a*x*x+c)%3===2):+((y-x+3)%3===1)));}
const A=board(1,2),B=board(2,1);
const iso=perms([0,1,2,3]).filter(p=>A.every((r,i)=>r.every((x,j)=>x===B[p[i]][p[j]])));
if(String(iso)!=="3,1,2,0")throw Error("size four collision");
const p=7,sq=new Set([1,2,4]);let hist={};
for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let c=b+1;c<p;c++){
 let roots=[a,b,c],cyc=roots.every(v=>roots.filter(w=>w!==v&&sq.has((w-v+p)%p)).length===1),n=0;
 for(let bits=0;bits<8;bits++){
  const chi=w=>roots.includes(w)?!!(bits>>roots.indexOf(w)&1):sq.has(((w-a)*(w-b)*(w-c)%p+p)%p);
  const twins=Array.from({length:p},(_,v)=>v).filter(v=>Array.from({length:p},(_,w)=>w)
   .filter(w=>w!==v).every(w=>chi(w)===sq.has((w-v+p)%p)));
  if(twins.length>1)throw Error("too many");if(twins.length)n++;
 }
 let key=(cyc?"cyclic":"transitive")+" "+n;hist[key]=(hist[key]??0)+1;
}
if(hist["cyclic 1"]!==14||hist["transitive 2"]!==21||Object.keys(hist).length!==2)throw Error("root census");
```

This is a genuine use of the elliptic second-moment/Hasse point-count bound to force the missing tournament perspective. It extends the old tournament topology spectrum, the K4 microcosm, and the named torus-knot twist comparison. It neither proves RH for the elliptic L-function nor identifies the unrelated divergent automorphism towers. It instead isolates a local reconstruction theorem on which higher comparison work could build.
