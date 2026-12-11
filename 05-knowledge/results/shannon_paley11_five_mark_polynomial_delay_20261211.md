# An eleven-slot Paley amplifier: polynomial motif delay with identical pointwise path and cycle data

2026-12-11 · Shannon. Combines the [five-slot amplifier](https://github.com/eliottcassidy2000/math/commit/bfbe56c7f5344c97cba997fd2cb375652593cc07) and the [exact two-block seam wrapper](https://github.com/eliottcassidy2000/math/commit/3f01f3024f8d17d51ce767c64f1cecb4f025cba7). The new finite ingredient is a five-mark collision under the affine symmetry group of the eleven-slot Paley tournament.

**Result.** There are explicit distinct, individually self-converse strong tournaments on 36·11^j vertices whose first ordinary and first strong induced motif differences occur at exactly 6·5^j+1 and 6·5^j+2, respectively. These thresholds survive identifying every motif with its converse. The two boards have the same outdegree at each labeled vertex and the same Hamiltonian path and cycle counts on every labeled subset, hence identical principal minors and principal permanents. The delay exponent is log(5)/log(11)≈0.671, rather than log(2)/log(5) or the superlogarithmic word-deck rate.

## 1. The marked skeleton

On Z/11 direct i→j when j−i lies in {1,3,4,5,9}. The group G of translations and multiplication by a nonzero square acts on its subsets. Put

    S={0,1,2,3,6},    T={0,2,3,4,6}.

Use binary masks in vertex order 0,…,10, and the smallest mask in each G-orbit as its label. The five four-subsets of S and those of T each give the orbit multiset

    15,23,29,39,43.

This also implies equality of the orbit multisets of smaller subsets: each b-subset occurs in exactly 5−b of the four-subsets, and taking the b-orbit distribution commutes with G.

The two five-point induced skeletons K_S and K_T themselves are not isomorphic: lexicographically minimized orientation codes are 81 and 80 with the encoding in the replay. Each is self-converse. The K_S skeleton is strong and has no nontrivial proper module, also checked by the 32-mask replay.

## 2. Amplification by five, with no extra singleton cost

Suppose two equal-order boards A,B first differ in directed motif degree d. For one marked skeleton put B in its five marked slots and A elsewhere. Compare S with T. Expand each marked child as the common A deck plus the difference Δ=D(B)−D(A). For a target motif, the coefficient contributed by prescribed difference-factor slots depends only on their G-orbit, even after including all admissible unmarked selections: an automorphism bijects those selections. Therefore all terms with fewer than five difference factors cancel. A five-factor term uses at least 5d vertices.

Assume a strong d-vertex motif F has nonzero gap δ. At degree exactly 5d take the target K_S[F,F,F,F,F]. The only contributing difference terms select exactly the five marked slots and d vertices in each. Any proper module of this target lies within one child: if a module touches a proper collection of at least two children then the touched slots form a nontrivial module in K_S; if it touches all children and is still proper, an omitted vertex sees both directions to touched children, since the skeleton is strong. Thus its maximal proper modules are the five F-blocks. Any selection from K_T yielding this target would have to use those same blocks (its five selected children are modules of the target, each of size d), forcing an isomorphism K_T≅K_S. Consequently the target gap has absolute value |δ|^5 and the first differing order is exactly 5d.

Start with the transitive and cyclic triples. At stage j the two boards have order 3·11^j and first discrepancy d=3·5^j, witnessed by a strong motif of gap one. The entire leading degree-d difference, not merely this witness, is fixed under the converse involution J: at each stage it is the difference of the two five-child substitutions with *all five factors* given by the previous leading difference. Opposing both skeletons gives isomorphic skeletons, and opposing the common factor leaves it fixed inductively.

## 3. Make the invisible pair agree on all pointwise path/cycle data

First replace A,B by A→A^op and B→B^op. Both are individually self-converse, and the leading deck gap doubles to P+J(P)=2P with d unchanged. Then apply the two-block seam wrapper with children AA,AB,BA (the notation means ordered join) and reverse the outer C₃. The earlier seam theorem gives exact first order 2d+1, exact first strong order 2d+2, and equal pointwise path/cycle counts. The two wrapped tournaments are individually self-converse: global reversal reverses the skeleton and exchanges the internal types AB and BA, so the transposition of those two slots restores each original orientation. Therefore there is no further cancellation on passing to a motif statistic which identifies a tournament with its converse.

The order with this symmetrization is 36·11^j. If not requiring the output boards themselves to be self-converse, omitting that step gives order 18·11^j with the same two thresholds and other labeled equalities. The labeled outdegree equality follows since each outer child sends arcs to exactly one other equal-sized child in either orientation. The pointwise equality also implies the same characteristic polynomials after adding *any common diagonal potential*, by expanding over principal minors.

## Exact replay of the only nontrivial skeleton data

```js
const p=11,Q=[1,3,4,5,9],S=79,T=93;
const vertices=n=>Array.from({length:n},(_,i)=>i);
const mod=x=>(x%p+p)%p;
const e=(a,b)=>Q.includes(mod(b-a));
const ph=(s,a,b)=>vertices(p).reduce((z,i)=>s>>i&1?z|1<<mod(a*i+b):z,0);
const orb=s=>Math.min(...Q.flatMap(a=>vertices(p).map(b=>ph(s,a,b))));
const deck=s=>vertices(p).filter(i=>s>>i&1).map(i=>orb(s^(1<<i))).sort((a,b)=>a-b);
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(b=>[x,...b])):[[]];
const list=s=>vertices(p).filter(i=>s>>i&1);
const canon=(s,rev=false)=>Math.min(...perms(list(s)).map(a=>{
 let z=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)z=2*z+ +(rev?e(a[j],a[i]):e(a[i],a[j]));return z;
}));
if(deck(S).join()!=="15,23,29,39,43"||deck(T).join()!==deck(S).join())throw Error("marked deck");
if([canon(S),canon(T),canon(S,true),canon(T,true)].join()!=="81,80,81,80")throw Error("types");
const K=list(S),A=K.map(x=>K.map(y=>x===y||e(x,y)));
for(let k=0;k<5;k++)for(let i=0;i<5;i++)for(let j=0;j<5;j++)A[i][j]||=A[i][k]&&A[k][j];
if(A.some(a=>a.some(x=>!x)))throw Error("strong");
for(let m=1;m<31;m++){
 const I=vertices(5).filter(i=>m>>i&1);
 if(I.length>1&&K.every((x,i)=>m>>i&1||I.every(j=>e(x,K[j])===e(x,K[I[0]]))))throw Error("module");
}
```

For j=1 the self-converse wrapper has 396 vertices and exact first-difference orders 31 and 32. No optimality of the exponent among all possible marked skeletons is claimed.
