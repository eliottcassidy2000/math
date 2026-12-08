# The two order-three actions on 1009 marked paths

Addendum to [the prime quartet and 1009 handoff](https://github.com/eliottcassidy2000/math/blob/5b9f2ca915c8f40d7c3ce131b59c67e14a4b496f/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md), [the binary clock on the 63 path tags](https://github.com/eliottcassidy2000/math/blob/cf5fe15e70891e9a09011b1b9e282f78e3aa93e6/05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md) and [the four marked spreads](https://github.com/eliottcassidy2000/math/blob/835b13ac764e68c624fcfab9c695938fb20861c8/05-knowledge/results/zsigmondy_quartic_tetrahedral_63_20261201/README.md). These are permutations of *marked path addresses*, not automorphisms of a tournament or routes in a Moore graph.

## 1. Two actual formulas on one path set

The 1009-path board has 63 two-run tags and 16 subsets of its four-vertex transitive block. The four holes at one corner can each be filled by one of the four named replacement paths, leaving one exceptional path as a singleton. Fix the previous matching. Read a tag as an element of the nonzero binary six-mask chart, then in a normal basis as \(g^a\in\mathbb F_{64}^\times\) for a chosen generator \(g\). Read the subset as \(b\). There is a bijection
\[
 \{*\}\sqcup(\mathbb Z/63\times\mathbb Z/16)\longleftrightarrow\mathbb F_{1009},
 \qquad *\mapsto0,\quad(a,b)\mapsto11^{16a+63b}.
\]
Indeed, the two exponent coordinates are coprime, and 11 generates the units (subtracting 1 from the exponent group size is not part of this assertion: its size is \(1008=2^4\cdot3^2\cdot7\)). The replay verifies nontrivial powers at \(1008/2,1008/3,1008/7\).

* The three-odd-shortcut multiplier \(27/8=634\bmod1009\) equals \(11^{16\cdot42}\); its map \(T:x\mapsto634x\) is \(a\mapsto a+42\), holding \(b\) fixed. On the binary field this is multiplication by the same primitive cube root \(\omega=g^{42}\) in every \(\mathbb F_4\)-coordinate.
* The binary two-slot rotation \(B\) is \(a\mapsto4a\), holding \(b\) fixed. On the prime-field *unit labels* this is \(x\mapsto x^{193}\), since \(193\equiv4\bmod63\) and \(193\equiv1\bmod16\); it also fixes 0. The 193 numerically equals the intermediate physical height in the earlier \(127\to193\to227\) repair, but is an exponent here, not that edit.

Both have order three. Their fixed-point counts are respectively 1 and \(1+\gcd(192,1008)=49\), so they are not conjugate even by an arbitrary reindexing. They commute because \(4(42)=42\bmod63\) (or \(193\equiv1\bmod3\)). They are independent generators of \(C_3\times C_3\).

The 21 projective directions are the cosets of \(\langle42\rangle\) in \(\mathbb Z/63\), i.e. the coordinate \(a\bmod21\). On the quotient, \(B\) fixes exactly the directions \(0,7,14\), and rotates the other 18 in six triples. On each fixed direction \(B\) acts by shifts \(0,21,42\), respectively: it is the identity on the first, and is one or the other ternary phase on the other two. Each of the six moving direction triples supports one free joint orbit of nine seeds. Thus the 63 tags split into three joint triples and six nine-orbits, and the **full marked path set splits into one singleton, 48 triples, and 96 nine-orbits**. Projective directions forget exactly which ternary phase the binary rotation induces on a fixed fiber.

## 2. The same actions on all 57 four-mark lines

Choose the normal basis coordinates as three pairs from the \(\mathbb F_4\) normal basis times the three \(\mathbb F_8\) normal generators. The pairs are ordered so Frobenius-squared cyclically permutes the three \(\mathbb F_4\) coordinates. Then \(T\) adds 1 to every nonzero phase exponent, and \(B\) permutes the three coordinates. The 57 lines from the four spreads are exactly the triples cut out, within a nonzero support, by the signed directions \((+,+,+),(+,-,-),(-,+,-),(-,-,+)\). Both actions preserve this family.

* Single-coordinate support: three axes, one joint triple.
* Two-coordinate support: nine equal-sign lines form three joint triples; the nine opposite-sign lines form one free joint orbit.
* Three-coordinate support: of the nine all-equal-sign lines, \(T\) fixes all, while the cyclic coordinate permutation fixes three and rotates the other six. The 27 remaining lines give three free joint orbits.

So on the **57 lines** the same \(C_3\times C_3\) has **three singletons, six triples, and four nine-orbits**. In particular \(T\) fixes the 21 lines of the original spread, while \(B\) fixes just three lines and rotates the other three spreads. This identifies the ternary phase with the actual old \(\mathbb F_4\) phase, without identifying it with the binary clock. The construction uses the chosen marks and normal-basis chart; forgetting those identifications does not automatically preserve it.

## Exact replay

```js
const m=x=>(x+3)%3, enc=v=>v[0]+4*v[1]+16*v[2], dec=i=>[i%4,(i>>2)%4,(i>>4)%4];
const dirs=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
const tr=(p,d,j)=>enc(p.map((x,i)=>x===3?3:m(x+j*d[i]))); // 3 denotes an absent coordinate
const key=x=>[...x].sort((a,b)=>a-b).join(",");
const lines=new Set();
for(const d of dirs)for(let n=0;n<63;n++)lines.add(key([0,1,2].map(j=>tr(dec(n),d,j))));
function line(l,k){
 return key(l.split(",").map(i=>{const p=dec(+i);return k===0?tr(p,dirs[0],1):enc([p[2],p[0],p[1]]);}));
}
const pow=(a,n,p)=>{let x=1;while(n){if(n%2)x=x*a%p;n=Math.floor(n/2);a=a*a%p;}return x;};
function tally(Set0,T,B){
 const seen=new Set(),count={},fixed=[0,0];
 for(const z of Set0){if(T(z)===z)fixed[0]++;if(B(z)===z)fixed[1]++;
 if(seen.has(z))continue;
 const L=new Set([z]);for(const u of L){const x=T(u),y=B(u);if(!Set0.has(x)||!Set0.has(y))throw Error();L.add(x);L.add(y);}
 count[L.size]=(count[L.size]??0)+1;for(const u of L)seen.add(u);
 }
 return {count,fixed};
}
for(const p of [2,3,7])if(pow(11,1008/p,1009)===1)throw Error("not primitive");
if(pow(11,16*42,1009)!==634||634*8%1009!==27)throw Error("clock mismatch");
console.log(tally(lines,x=>line(x,0),x=>line(x,1)));
console.log(tally(new Set(Array.from({length:1009},(_,i)=>i)),x=>634*x%1009,x=>pow(x,193,1009)));
```
