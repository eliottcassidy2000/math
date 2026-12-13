# Moving the tournament mark: eight states, seven labels, or sixty transitive states

In the [Alexander exterior comparison](https://github.com/eliottcassidy2000/math/blob/5b0651d53bde2ef79bc1f0e779c699afeb48b643/research/alexander_horned_sphere_tournament_spectrum_and_holonomy_20261213.md), transport preserving a fixed finite tournament on its fiber is trivial. Instead let transport *relabel* the tournament, making the state a labeled tournament in the orbit of one chosen board. All the states still have the same intrinsic spectrum. The thresholds below count distinct board states, not only the vertex labels.

**Exact orbit thresholds.** The fewest states in a nontrivial orbit is **eight**, attainable on **seven vertex labels** and not on fewer labels. If one permits only five labels, the fewest states is **twelve**. If the marked board itself must be transitive, the fewest states is **sixty**, attainable already on five labels. These are different from the five sheets needed for an ordinary nontrivial cover with no tournament-board requirement.

## Eight states are necessary

Let P be the finite image of the horned exterior group on the vertex labels. It is perfect. A moving state has stabilizer H≤P inside the automorphism group of a tournament, so H has odd order (an involution would reverse the arc of one of its swapped pairs). Since P is perfect and nontrivial, Feit–Thompson excludes odd order. In fact 4 divides |P|: if |P| were 2 mod 4, an involution would act in the regular representation as an odd number of transpositions, producing a nontrivial sign character of P. Hence [P:H] is a multiple of four. A nontrivial orbit of size four would give a nontrivial perfect image inside the solvable group S₄, which is impossible. Therefore [P:H]≥8.

## Seven labels attain eight states

Use the seven nonzero vectors of F₂³ as labels and identify them with the powers of a primitive element of F₈, indexed by Z/7. Put i→j when j−i is in {1,2,4}. Both multiplication by the primitive element and Frobenius squaring are F₂-linear. On the indices they are translation by 1 and multiplication by 2, preserving the tournament and giving a 21-element subgroup of GL(3,2). Since |GL(3,2)|=(8−1)(8−2)(8−4)=168, its orbit has size at most eight; the exact check below gives size eight. The same check shows every element of GL(3,2) is a commutator. Therefore assign the whole group to generators at any sufficiently large free level in the horned exterior exhaustion and recursively extend through all higher levels, choosing a commutator pair for each image. This gives a surjection onto GL(3,2), so the calculated orbit is realized by actual exterior monodromy.

Fewer labels cannot give an eight-state orbit. On at most six labels, P embeds into A₆ since its sign is trivial. If [P:H]=8 with |H| odd, the possible orders of P divide 360 and are 8,24,40,72,120,360. The first four are solvable by Burnside's two-prime theorem, 120 is impossible by simplicity of A₆ (an index-three subgroup gives a nontrivial action on three points), and 360 would require a subgroup H of order 45. Such a subgroup would have a normal Sylow 5 subgroup (its number divides nine and is 1 mod 5); it would then lie in the normalizer of a 5-cycle subgroup in S₆, which has order 20. This is impossible.

## Five labels, and the transitive endpoint

On only five labels a nontrivial perfect P is A₅, since every group of smaller order is solvable. An odd subgroup H cannot have order 15: any group of that order is cyclic, and A₅ contains no element of order 15. Thus |H|≤5 and [P:H]≥12. On the regular cyclic tournament of order five, the five rotations preserve the arcs and lie in A₅, attaining 12.

A transitive tournament has a rigid total order, hence no nonidentity automorphism. Now H=1 regardless of the number of labels, so the 60-element lower bound for a nontrivial perfect group applies to the entire orbit. The A₅ action on a transitive five-label board attains it.

The structural distinction is thus between a spectrum-preserving family of boards and preservation of a single labeled board. A nontrivial exterior loop needs the former. The ordinary sphere's simply connected exterior still cannot move any of these states by monodromy.

### Replay

The code uses F₈=F₂[x]/(x³+x+1); multiplication by x generates the seven nonzero vectors. It enumerates all basis images, all ordered commutators, and the tournament orbit.

```js
function mul2(a,b){
 let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&8)a^=11;}return c;
}
const pow=[1];for(let i=1;i<7;i++)pow.push(mul2(pow[i-1],2));
if(new Set(pow).size!==7||mul2(pow[6],2)!==1)throw Error('field');
const G=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
 const L=pow.map(x=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
 if(new Set(L).size===7&&L.every(x=>x))G.push(L.map(x=>pow.indexOf(x)));
}
const mul=(p,q)=>q.map(i=>p[i]), inv=p=>p.map((_,j)=>p.indexOf(j));
const key=p=>p.join(''), D=new Set();
for(const p of G)for(const q of G)D.add(key(mul(mul(mul(p,q),inv(p)),inv(q))));
const beat=(i,j)=>[1,2,4].includes((j-i+7)%7);
const word=p=>Array.from({length:7},(_,i)=>Array.from({length:7-i-1},(_,k)=>+beat(p[i],p[i+k+1])).join('')).join('');
const O=new Set(G.map(word));
if(G.length!==168||D.size!==168||G.some(x=>!D.has(key(x)))||O.size!==8)throw Error('orbit');
console.log(G.length,D.size,O.size);
```
