# Exact linearly growing center-deletion distance along one strong SC blue edge

**PROVED all m≥3.** Answers the [canonical odd-to-even self-converse center deletion question](https://github.com/eliottcassidy2000/each-problem/commit/d7896ab979a57705b44c42b2634af65f7aca70be). Every odd SC class has a well-defined even SC deletion class, because reversing involutions are conjugate by ordinary automorphisms and each has one fixed center. This construction determines the distortion of one explicit edge precisely, not the maximal possible distortion.

Let N=2m+1 and label vertices in Z/N. Start with the cyclic carousel: i→i+d for d=1,...,m (mod N). Form T by reversing only the chord arcs

    i→i+m,  i=2,...,m−1.

Form T' by reversing the additional chord m→2m. Both remain strong, because the original unit-increment Hamilton cycle is untouched. Their score multisets differ: T has m−2 scores m−1, m−2 scores m+1 and five scores m; T' has m−1 scores m−1, m−1 scores m+1 and three scores m. So they are distinct ordinary and folded classes adjacent along a genuine strong SC blue edge.

Reflection J(i)=−i reverses the carousel and permutes its length-m chord positions by i→−i−m=m+1−i mod N. The reversed interval [2,m−1] is invariant. Thus J reverses T, center0. Similarly J'(i)=1−i reverses T' because its interval [2,m] is invariant under i→m+2−i. J' has center m+1. Both cards A=T−0 and B=T'−(m+1) are even SC.

## Exact score distributions of the cards

Parent T's reversed-arc sources [2,m−1] lose one score unit, their targets [m+2,2m−1] gain one. Deleting zero subtracts one from every i=m+1,...,2m, and no reversed chord touches zero. Hence card A has exactly m scores m−1 (vertices 2,...,m−1,m+1,2m) and m scores m (all others).

In T', reversed sources are [2,m], targets [m+2,2m], no reversed arc touches m+1. Deleting m+1 subtracts one from i=1,...,m. Therefore card B has m−1 scores m−2 (vertices 2,...,m), one score m−1 (vertex1), one score m (vertex0), m−1 scores m+1 (vertices m+2,...,2m).

Optimal matching of sorted score vectors gives L¹ difference 2(m−1). Each arc flip changes only two scores by one, so any edit path must have length at least m−1. Suppose equality. Then every relabeling realizing it must attain the sorted score bound. It maps the low-score group of A to the low-score group {1,...,m} of B, and the high-score group to its complement. Every mismatch must lower one low score and raise one high score; an internal low-group mismatch would increase a low score, requiring an additional compensating flip and violating equality. Yet the low induced group of A contains the directed cycle

    2 → m+1 → 2m → 2,

where the three differences are m−1,m−1,3 (for m=3 the final arc is an unreversed length-m chord). B's low group {1,...,m} is transitive, all arc lengths <m. Thus internal mismatch is unavoidable, ruling out equality m−1. Distance ≥m.

The following named relabeling attains m. Match i=1,...,m+1 in A to i−1 in B, and every i=m+2,...,2m to itself. Within each block no arc changes; on cross pairs i≤m+1<j the positive modular difference increases by one. For old difference ≤m−2 or ≥m+1 there is no mismatch. At difference m−1 the child length-m chord is reversed precisely for i=3,...,m+1. At difference m the old chord is reversed except when i=m, giving mismatch (m,2m). Thus the exact error set is

    {(i,i+m−1): 3≤i≤m+1} ∪ {(m,2m)},

size (m−1)+1=m. Hence ordinary flip distance between deletion images is exactly m. Both are SC, so taking the quotient by converse cannot shorten their metric (the minimum over a target and its converse is the same). In particular no constant Lipschitz bound exists for canonical center deletion, and the distortion along these strong blue edges has order n.

## Archive context

* [Center deletion fiber theorem and order7 distance3](https://github.com/eliottcassidy2000/each-problem/commit/d7896ab979a57705b44c42b2634af65f7aca70be): canonical class map need not preserve adjacency.
* [Rank-two SC degree correction](https://github.com/eliottcassidy2000/math/commit/5b559b452875cc901b079bb9a98be6525a609754): typical fixed-center SC adjacency and isolated rare local corrections; this family instead has a single large alternating path of two anti-involutions shifting the center across the cyclic chart. Rare high-support events matter for the worst-case metric.
* [Odd SC one conjugacy orbit](https://github.com/eliottcassidy2000/abstract-structures/commit/e4b7c1926131ab0efe769f2bdc6be411da202323): fixed-center gauge is legitimate but cannot force identical centers in adjacent boards.
* Eplett [Self-Converse Tournaments](https://doi.org/10.4153/CMB-1979-004-6), first-page involution argument. We use explicit reflections on the cyclic labels rather than a probabilistic converse assumption.

No claim that m is the global maximum distortion. Trivially a single flip and replacement of at most one deleted vertex bounds distortion by n−1; finding the sharp global maximum is a separate finite/extremal problem.

## Replay

Literal permutation distance at m=3..7 gives 3,4,5,6,7. Direct degree, reflection checks for m=3..200 (198 boards of each kind). The displayed relabeling is an all-order certificate, independently of brute force.

```js
function boards(m){let n=2*m+1,make=l=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{if(i===j)return 0;let d=(j-i+n)%n;if(d<=m)return +(d!==m||i<2||i>=2+l);return +(d===m+1&&j>=2&&j<2+l)}));let T=make(m-2),U=make(m-1);const del=(A,i)=>A.filter((_,j)=>i!==j).map(r=>r.filter((_,j)=>i!==j));return {T,U,A:del(T,0),B:del(U,m+1)}}
function dist(A,B){let n=A.length,da=A.map(r=>r.reduce((a,b)=>a+b,0)),db=B.map(r=>r.reduce((a,b)=>a+b,0)),p=Array(n).fill(-1),ord=Array.from({length:n},(_,i)=>i).sort((i,j)=>da[i]-da[j]),best=n*(n-1)/2;function rec(k,used,c){if(c>=best)return;if(k===n){best=c;return}let i=ord[k];for(let j=0;j<n;j++)if(!(used>>j&1)){let z=c;for(let t=0;t<k;t++){let a=ord[t];z+=+(A[i][a]!==B[j][p[a]])}if(z<best){p[i]=j;rec(k+1,used|1<<j,z)}}}rec(0,0,0);return best}
for(let m=3;m<=7;m++){let {A,B}=boards(m);console.log([m,dist(A,B)])}
let N=0;for(let m=3;m<=200;m++){let {T,U,A,B}=boards(m),n=2*m+1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(T[i][j]===T[(n-i)%n][(n-j)%n]||U[i][j]===U[(n+1-i)%n][(n+1-j)%n])throw Error("anti")}let s=(X)=>X.map(r=>r.reduce((a,b)=>a+b,0)).sort((a,b)=>a-b),D=s(A),E=s(B),z=D.reduce((t,v,i)=>t+Math.abs(v-E[i]),0);if(z!==2*(m-1))throw Error("L1");N++}console.log({N})
```
