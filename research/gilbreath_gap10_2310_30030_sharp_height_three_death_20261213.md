# Gap cap 10: two larger wheels force the second height drop

**Computer-assisted exact finite result.** For any block of consecutive primes >11 with raw gaps at most 10, normalized heights are at most 2 at difference depth 41. If the primes exceed 13, depth 35 suffices. These depths are sharp in the respective residue-wheel models. With the 17 clock and Lucas bit, depth 31 suffices on primes >17; a 32-point pattern surviving all prime congruences attains height 3 at depth 30, so no wheel-only bound can do better. This is a drop from cap 3 to cap 2, not a binary-collapse claim.

This follows the [cap-10 obstruction on the 210-wheel](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e). Its periodic 28-slot orbit demonstrates that merely breaking the earlier five-slot cycle at 7 does not guarantee a height drop. Here the search keeps the entire finite-state language, not only those motifs. It uses the [marked backward expansion](https://github.com/eliottcassidy2000/math/blob/ad81ccdbc18760b2457c62b94c79399d94325ac2/research/gilbreath_zero_seed_triangular_grid_sharp_unit_wall_20261213.md) in its extreme-height form.

## Why the graph is exhaustive

Write g=(raw gap)/2−1, so g is in 0,...,4. A depth-two height 4 would force all three starting gaps to be in {0,4}: any maximal child forces parents 0 and 4, and zero children force equal parents. Those raw gaps are 2 and 10. Since both are nonzero mod 3, avoiding 0 mod 3 would force them to alternate; their two outside values would be equal and the second difference zero. Thus row two is capped by 3.

A height 3 at depth t≥2 forces the whole ancestor interval at row two to be {0,3}-valued, of length t−1. Conversely, within such an interval divide by 3 and the apex is exactly the Lucas XOR. Use a state (r,a,b), where r is the current prime residue and a,b are the two last normalized gaps. Admit it iff r, r−2(b+1), and r−2(a+b+2) are units modulo W. Append c exactly when r+2(c+1) is a unit and h=||a−b|−|b−c|| lies in {0,3}. Label the edge by h/3. This state construction records all locally legal raw gap words on the wheel and literally computes the correct row-two labels. Paths are allowed to start at any state.

| Wheel W | States | Edges | Longest path bearing row-two labels | Last height-3 depth |
|---:|---:|---:|---:|---:|
| 2310 | 1440 | 1233 | 39 | 40 |
| 30030 | 14400 | 11139 | 33 | 34 |

Both graphs are acyclic by Kahn's algorithm. Each has exactly two maximum-length paths; both have Lucas parity 1. At 2310 a residue-727 witness starts with the following normalized tape, while at 30030 the residue-14587 witness is its displayed prefix of length 35:
```
1,0,4,3,4,3,4,3,2,1,0,4,0,4,0,1,0,4,0,4,0,1,2,3,2,1,0,1,2,3,4,3,4,3,2,1,2,3,2,1,2
```
These are valid wheel words. They need not be prime sequences. Since absolute differences never exceed the previous row's maximum, the drop then persists for any nonempty remaining row. In the deterministic framework of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1#S5), the remaining challenge includes taller initial caps and the later height-2 obstructions. This computation rules out *every* row-two height-three path at these lengths on the named wheels, but says nothing by itself about height two.

## Standalone replay

```javascript
for (const [W,N,E,L] of [[2310,1440,1233,39],[30030,14400,11139,33]]) {
  const P=[2,3,5,7,11,13].filter(p=>W%p===0);
  const unit=r=>P.every(p=>r%p!==0);
  const ID=(r,a,b)=>25*r+5*a+b;
  const G=new Map();
  for(let r=0;r<W;r++) if(unit(r))
    for(let a=0;a<5;a++) for(let b=0;b<5;b++)
      if(unit(r+W-2*(b+1)) && unit(r+W-2*(a+b+2))) {
        let out=[]; G.set(ID(r,a,b),out);
        for(let c=0;c<5;c++) {
          let s=(r+2*(c+1))%W, h=Math.abs(Math.abs(a-b)-Math.abs(b-c));
          if(unit(s)&&(h===0||h===3)) out.push([ID(s,b,c),h/3]);
        }
      }
  const check=b=>{if(!b)throw Error('certificate failed')};
  check(G.size===N && [...G.values()].reduce((s,e)=>s+e.length,0)===E);
  let indeg=new Map([...G.keys()].map(k=>[k,0]));
  for(const es of G.values()) for(const [v] of es) {
    check(G.has(v)); indeg.set(v,indeg.get(v)+1);
  }
  let order=[...G.keys()].filter(k=>!indeg.get(k));
  for(let j=0;j<order.length;j++) for(const [v] of G.get(order[j])) {
    indeg.set(v,indeg.get(v)-1); if(!indeg.get(v))order.push(v);
  }
  check(order.length===N);
  let tail=new Map();
  for(const k of order.reverse())
    tail.set(k,Math.max(0,...G.get(k).map(([v])=>1+tail.get(v))));
  check(Math.max(...tail.values())===L);
  let seen=0, high=0;
  function walk(k,z) {
    if(z.length===L) {
      seen++;
      let p=0;
      for(let j=0;j<L;j++) if((j&(L-1))===j)p^=z[j];
      high+=p; return;
    }
    for(const [v,b] of G.get(k))
      if(z.length+1+tail.get(v)>=L)walk(v,z.concat(b));
  }
  for(const k of G.keys())if(tail.get(k)===L)walk(k,[]);
  check(seen===2 && high===2);
  console.log({W,N,E,L,seen,high,deathDepth:L+2});
}
```

## All congruence screens stop at depth 31

The same search with *all* prime congruences certifies an exact obstruction to further wheel-only improvement. The [independent next-wheel result](https://github.com/eliottcassidy2000/math/commit/88af63f82aac375fdd4a22432fac36a68c92f2b8) also finds death by depth 31 on the 17 clock. Starting from the 30030 DAG we can add any prime p without enlarging the state: compute the integer offsets of a path and reject it exactly when those offsets cover every residue mod p. Existence of a compatible start for all retained primes then follows by CRT. Full residue coverage cannot be undone by appending gaps, so prune at the first failure. It suffices to check through 31: every path has at most 35 gaps and therefore 36 offsets, fewer than 37.

| Additional sieves through p | Largest admissible number of row-two cells | Greatest depth with apex 3 | Top-depth residue-labelled path witnesses mod 30030 |
|---:|---:|---:|---:|
| 13 | 33 | 34 | 2 |
| 17 | 30 | 30 | 4 |
| 19 | 29 | 30 | 2 |
| 23 | 29 | 30 | 2 |
| 29 | 29 | 30 | 2 |
| 31 | 29 | 30 | 2 |

Two witnesses at depth 30 survive *every* prime. One has starting residue 14587 mod 30030 and offsets:

```
0,4,6,16,24,34,42,52,60,70,72,82,84,94,102,112,114,124,126,136,144,150,154,156,160,166,174,184,192,202,210,216
```
Its successive normalized gaps are:

```
1,0,4,3,4,3,4,3,4,0,4,0,4,3,4,0,4,0,4,3,2,1,0,1,2,3,4,3,4,3,2
```
At depth two the high indices are 0, 1, 7, 11, 13, 17 (zero-based). At depth 30 the Lucas submasks of 28 keep index 0 and none of the other high indices. Direct replay gives apex 3. Thus no prime-residue wheel, even using all primes and enforcing literal shared integer signs, can guarantee the drop before depth 31. This witness is an admissible offset pattern, not a claim of observed consecutive primes.

**Conditional exactness on primes.** Under the prime-tuples conjecture for primitive affine linear forms, this 32-point offset pattern occurs on consecutive primes infinitely often. For each missing offset between its endpoints choose a different prime >216 and fix the translation by CRT to make that offset divisible by the chosen prime. None of the 32 wanted offsets collides with it. For primes dividing that auxiliary modulus, no required linear form vanishes. For all other primes the translation parameter traverses every residue, and admissibility of the offset set ensures there is no fixed prime divisor. The prime-tuples conjecture gives all wanted primes on that progression; sufficiently far along it the omitted points are composite. No unconditional prime occurrence is inferred.

For reproducibility add this block inside the previous replay's loop, after G has been built and the Kahn check has passed:

```javascript
if(W===30030){
  const ps=[13,17,19,23,29,31], mx=ps.map(p=>({p,L:0,depth:0,count:0}));
  for(const k of G.keys()){
    const r=Math.floor(k/25), a=Math.floor((k%25)/5), b=k%5;
    function visit(key,bits,offsets,npass){
      const residue=Math.floor(key/25);
      for(const [v,h] of G.get(key)){
        const delta=(Math.floor(v/25)-residue+W)%W;
        const q=offsets.concat(offsets[offsets.length-1]+delta), z=bits.concat(h);
        let t=0; for(let j=0;j<z.length;j++)if((j&(z.length-1))===j)t^=z[j];
        let passed=0;
        for(let i=0;i<npass;i++){
          const p=ps[i];if(i&&q.length>=p&&new Set(q.map(y=>y%p)).size===p)break;
          passed++;
          mx[i].L=Math.max(mx[i].L,z.length);
          if(t){if(mx[i].depth<z.length+1){mx[i].depth=z.length+1;mx[i].count=0;}
          if(mx[i].depth===z.length+1)mx[i].count++;}
        }
        visit(v,z,q,passed);
      }
    }
    visit(k,[],[0,2*(a+1),2*(a+b+2)],ps.length);
  }
  console.log(mx);
}
```
