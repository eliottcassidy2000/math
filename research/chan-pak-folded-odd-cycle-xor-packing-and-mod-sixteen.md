# Folding odd-cycle packings gives an exact XOR rule for Hamiltonian paths

[The mirror-overlap bit](https://github.com/eliottcassidy2000/math/blob/477146ede732dfc725f3bfbd9218f016edbd27e9/research/euler-tournament-mirror-overlap-hamilton-mod-eight.md) distinguishes even antipodal path counts modulo eight. Keeping the *relative orientation of two cycle orbits* gives the next bit and, more generally, an exact folded packing formula.

Work with a tournament with a fixed-point-free anti-involution. All its directed odd cycles come in two-element mirror orbits. Choose one representative C_i per orbit, and write C_i* for its mate. Between distinct orbits there are two possible disjointness modes:
- parallel, if C_i and C_j are disjoint;
- crossed, if C_i and C_j* are disjoint.

The other two orientation choices have the same disjointness by reflection. Let B count orbits whose two mates are disjoint, O count those whose mates intersect, and Q count unordered pairs of distinct orbits with exactly one mode. Then
```
Ham(T) ≡ 1 + 4 O + 8(B+Q)   (mod 16).
```

## The exact folded expansion

Use the [Grinberg–Stanley cycle expansion](https://arxiv.org/abs/2307.05569), with weight 2 per selected nontrivial odd cycle. Select a set S of orbits to use once and a disjoint set D to use twice. Reject the chart if any doubled orbit has intersecting mates, if two doubled orbits clash in any vertex, or if a doubled orbit clashes with a single orbit. In the last test a clash with either representative is equivalent to a clash with both, because the doubled orbit is invariant.

Among single orbits reject if some pair allows neither disjointness mode. Ignore pairs with both modes. Each remaining pair gives one XOR equation on its two orientation bits: parallel requires XOR 0, crossed requires XOR 1. Reject if the equations are inconsistent, equivalently if the sum of the edge labels around some constraint cycle is odd. Otherwise the number of assignments is 2^c, with c the number of connected components of the constraint graph, including isolated vertices. The entire accepted chart contributes
```
2^(|S|+2|D|+c)
```
to the exact Hamiltonian count. Sum over the disjoint choices of S,D. Changing a representative flips the corresponding orientation variable, so the consistency and component count do not depend on those orientations. This is an exact XOR model after naming *whole cycle supports*, not an assertion that a tournament histogram remembers them.

Modulo 16, one single orbit contributes 4, and one double orbit contributes 4. Two single orbits contribute 8 exactly when one mode survives, 16 when both modes survive, and zero otherwise. Every larger nonempty type has exponent at least four (when S is nonempty, c≥1). The single-orbit and double-orbit terms therefore sum to 4O+8B. This proves the stated congruence.

## Concrete mod-sixteen collision

Use the normalized antipodal encoding from the [small spectra](https://github.com/eliottcassidy2000/math/blob/07ae4d4831e6a9ff6aa2b47c9a16be830c788cb8/research/chan-pak-antipodal-paley-mod-eight-and-small-spectrum.md): each positive slot i points to i′; for i<j record the arcs i→j and i→j′ as successive bits, in lexicographic pair order. With four pairs, codes 51 and 286 each have
```
(triangles, pentagons, heptagons) = (16,52,60),
mirror-fixed paths = 29,   B=4,   O=60.
```
Nevertheless Q is 17 versus 16 (both have exactly one two-mode orbit pair), and the Hamiltonian totals are 425 versus 417. Thus even the full odd-cycle histogram and the exact mod-eight overlap statistic, together with the count of double-compatible orbits and fixed paths, miss the next bit. Both charts occur in centered Paley at all sufficiently large primes 3 mod 4 by the same finite-field embedding argument.

The witness overlap counts can be replayed directly by listing odd cycles with their least vertex first:
```js
function get(m,k){const n=2*m,slots=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)slots.push([i,j],[i,j+m]);function board(k){let A=Array(n).fill(0);for(let i=0;i<m;i++)A[i]|=1<<(i+m);for(let t=0;t<slots.length;t++){let [i,j]=slots[t],ii=(i+m)%n,jj=(j+m)%n;if(k>>t&1){A[i]|=1<<j;A[jj]|=1<<ii;}else{A[j]|=1<<i;A[ii]|=1<<jj;}}return A;}
 const A=board(k),cycles=[];function go(a,mask){let h=a[0],t=a.at(-1);if(a.length>=3&&(a.length&1)&&(A[t]>>h&1))cycles.push(a);for(let i=h+1;i<n;i++)if(!(mask>>i&1)&&(A[t]>>i&1))go([...a,i],mask|1<<i);}
for(let j=0;j<n;j++)go([j],1<<j);
let reps=[];const mk=a=>a.reduce((m,i)=>m|1<<i,0);
for(let a of cycles){let b=a.map(x=>(x+m)%n).reverse(),j=b.indexOf(Math.min(...b));b=[...b.slice(j),...b.slice(0,j)];if(a.join()<b.join())reps.push([mk(a),mk(b)]);}
let U=0,V=0;for(let i=0;i<reps.length;i++)for(let j=0;j<i;j++){let a=reps[i],b=reps[j],k=+!(a[0]&b[0])+ +!(a[0]&b[1]);if(k===1)U++;if(k===2)V++;}
return [k,cycles.length,reps.length,reps.filter(([a,b])=>!(a&b)).length,U,V];}
console.log(get(4,51));  // [51, 128, 64, 4, 17, 1]
console.log(get(4,286)); // [286,128, 64, 4, 16, 1]
```

Archive transfers: [the rooted tournament flip receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) keeps XOR tied to an actual relation; [the Paley mirror-path collisions](https://github.com/eliottcassidy2000/math/blob/3f606a6a4d388244dcc83f00bb8fc818a10737f1/research/euler-paley-six-vertex-mirror-fixed-path-collisions.md) motivate distinguishing nonfixed orbits from their total; the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates individual feasibility from consistency around several overlaps. This describes a special tournament class, not an unrestricted Chan–Pak realization theorem.
