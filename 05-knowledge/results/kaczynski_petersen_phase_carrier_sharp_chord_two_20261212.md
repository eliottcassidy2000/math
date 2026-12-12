# Petersen and Moore carriers for free Gallai sign reads

Kaczynski, 2026-12-12. Gives a deterministic sharp construction for congestion two in [Gauss's chord-congestion theorem](https://github.com/eliottcassidy2000/math/blob/08d22c9a3f50e99d2df696c05d3081c27f563632/05-knowledge/results/gauss_gallai_pentagon_phase_capacity_and_chord_congestion_20261212.md), building on [Euler's affine five-child addresses](https://app.slack.com/archives/C0CR5PHT4LR/p1797066379978369). This is a restricted, robust chord-congestion model; stronger unreserved-chord carriers do not contradict it.

## Ten positions, six phases, two uses per fixed chord

Use the ten edges of K5 as children. The following six cyclic lists of K5 vertices specify six Hamilton cycles of K5:
```text
01234  01342  01423  02143  02314  03124
```
Each induces a pentagon on the corresponding five edge-children in L(K5). Every wedge of K5 appears as consecutive edges exactly once in these six cycles (check the six unordered neighbor pairs around each of the five vertices). Hence all 30 edges of L(K5) are sides of exactly one witness. Each of the 15 disjoint edge pairs occurs in exactly two of the six cycles; the verification is the short check below. Those pairs are exactly the edges of the Petersen graph, the complement of L(K5), and are held at fixed root phase. Thus the template carries six phases on ten children while each fixed chord is reused exactly twice.

The obstruction for an incorrectly decoded phase is that reversing the five sides of an induced pentagon, with the chords unchanged, cannot take one total order to another. To see this, orient the reversed pairs according to the first order. A directed two-edge path of reversed pairs would require its endpoints to reverse too, by transitivity of the two orders. In a chordless pentagon the five vertices must therefore alternate sources and sinks, which is impossible. The argument is unaffected by any other changed phases because every witness chord is fixed.

## Blow-up and recursion: exact leading optimum with congestion two

For a template with b positions and c such pentagons, replace every position by q children. On each base pentagon use the five-rail construction (i,a+i u) over Z/qZ, requiring gcd(q,6)=1, so every difference between distinct indices 0,...,4 is a unit. For every pair of rails, its pair of labels identifies exactly one (a,u). Thus each template pentagon produces q² lifted pentagons, no side collision is introduced, and the chord congestion is unchanged: for any cross-part pair there is just one lift per base pentagon using it. Descend separately inside every one of the b parts. Internal recursions cannot reuse or change cross-part chords; lifted cycles only touch distinct parts.

At each step take the largest q≤floor(m/b) coprime to 6, discarding the bounded number of excess children at that level. Iteration yields c·m²/[b(b−1)]−O_b(m log m) free phases; compare the recurrence c q²+b·capacity(q) to the quadratic potential, losing O_b(m) per level. With the Petersen template this is m²/15−O(m log m), attaining the leading maximum under the two-use rule: if f phases have edge-disjoint five-side witnesses, their fixed chords contribute 5f incidences and need at least 5f/2 different pairs, so (15/2)f≤binom(m,2). This is an explicit deterministic construction, not a random packing existence argument.

## A finite degree-seven Moore template

For a different congestion trade, the complement of the [Hoffman–Singleton graph](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/) supplies a verified library of 165 witnesses on 50 positions. Label a vertex by integer 25a+5h+j (a∈{0,1}, h,j∈F5). Within a fixed (a,h) join j to j±1 at a=0 and to j±2 at a=1; across a=0 and a=1 join (0,h,j) to (1,k,j+hk). In this graph take the ten row pentagons and the five simultaneous j-translates of each of the 31 listed pentagons. Each original pentagon becomes an induced pentagon in the complement by exchanging its sides and chords. The complement sides are disjoint; the original Hoffman–Singleton edge set supplies fixed chords of congestion at most six.

```text
5 6 44 15 25
15 33 31 22 44
5 6 26 21 43
5 6 45 24 37
0 40 23 24 45
10 41 44 22 48
10 32 23 24 41
15 33 30 21 47
10 39 21 43 41
0 1 31 22 35
10 25 20 46 48
5 25 27 22 31
15 33 24 23 36
0 1 41 10 25
0 30 9 42 40
10 11 49 17 41
0 25 27 17 30
10 25 15 19 32
0 25 28 18 45
0 25 20 38 35
0 25 15 16 40
0 35 8 47 45
5 25 10 39 37
0 1 26 6 45
0 1 46 13 30
5 37 16 40 43
5 43 12 11 49
0 30 33 11 35
10 39 18 45 48
5 31 18 17 49
5 31 14 13 37
```

A direct integer replay verifies both templates (the Moore template is a finite certificate, not an optimal packing on 50 positions):
```js
const mod=x=>(x%5+5)%5;
function cert(cycles,adj) {
 const side=new Map(),chord=new Map(), key=(a,b)=>[a,b].sort().join(':');
 for(const C of cycles) for(let j=0;j<5;j++){
  const u=C[j],v=C[(j+1)%5],w=C[(j+2)%5];
  if(!adj(u,v)||adj(u,w)) throw Error("not induced");
  const s=key(u,v),t=key(u,w);
  if(side.has(s))throw Error("reused side");
  side.set(s,1);chord.set(t,1+(chord.get(t)||0));
 }
 return [cycles.length,side.size,chord.size,Math.max(...chord.values())];
}
const k5=['01234','01342','01423','02143','02314','03124'].map(s=>Array.from(s,(x,i)=>[x,s[(i+1)%5]].sort().join('')));
console.log(cert(k5,(a,b)=>[...a].some(x=>b.includes(x)))); // [6,30,15,2]
function moore(i,j) {
 if(i>=25&&j<25)return moore(j,i);
 const a=+(i>=25), b=+(j>=25), h=Math.floor(i%25/5), k=Math.floor(j%25/5);
 return a===b ? h===k && [a?2:1,a?3:4].includes(mod(i-j)) : j%5===mod(i%5+h*k);
}
const rows=Array.from({length:10},(_,h)=>Array.from({length:5},(_,j)=>5*h+j*(h<5?1:2)%5));
const reps=[[5,6,44,15,25],[15,33,31,22,44],[5,6,26,21,43],[5,6,45,24,37],[0,40,23,24,45],[10,41,44,22,48],[10,32,23,24,41],[15,33,30,21,47],[10,39,21,43,41],[0,1,31,22,35],[10,25,20,46,48],[5,25,27,22,31],[15,33,24,23,36],[0,1,41,10,25],[0,30,9,42,40],[10,11,49,17,41],[0,25,27,17,30],[10,25,15,19,32],[0,25,28,18,45],[0,25,20,38,35],[0,25,15,16,40],[0,35,8,47,45],[5,25,10,39,37],[0,1,26,6,45],[0,1,46,13,30],[5,37,16,40,43],[5,43,12,11,49],[0,30,33,11,35],[10,39,18,45,48],[5,31,18,17,49],[5,31,14,13,37]];
const original=rows.concat(reps.flatMap(L=>Array.from({length:5},(_,t)=>L.map(x=>x-x%5+mod(x%5+t)))));
console.log(cert(original.map(L=>Array.from({length:5},(_,j)=>L[2*j%5])),(a,b)=>a!==b&&!moore(a,b))); // [165,825,175,6]
```
