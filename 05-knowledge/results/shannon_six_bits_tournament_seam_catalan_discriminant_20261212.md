# Six marked bits: five-vertex tilings, the seam hexagon, and the Catalan cubic

## The marked tournament dictionary

Order a tournament spine (1\to2\to3\to4\to5). Its six free chords (i,j) ((j\ge i+2)) identify with the six edges of a tetrahedron on (1,2,3,4) by ((i,j)\mapsto(i,j-1)). This is a bijection of binary cubes, not just an equality of counts; toggling one seam population toggles one tournament tiling bit.

Mark vertex 1 of the tetrahedron. Match the doubled-word types ABC, BCA, CAB to the three edges from vertex 1, in the order of their first letter A, B, C. Match each singleton type to the edge opposite its same-first-letter doubled partner. The three exceptional pairs of heavy doubled types and the three lone heavy doubled types from [the two-level envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) are precisely the nonempty proper subsets of the marked star. Their Hamming adjacency is the six-cycle alternating singleton and doubleton. For (2+\sqrt3<t\le4), just its three doubletons show a gap; for (t>4) the whole six-cycle does. This is a statement about which masks leave the balanced sampled envelope, not a tournament Hamilton-count formula.

**What forgetting the mark loses.** Use bit order 13,14,15,24,25,35, with 1 reversing a chord from the forward order. There are 12 tournament classes before and 10 after merging converses. Each of the six exceptional masks has a nonexceptional mask in the same merged node. More sharply, **masks 2, 3, 9 are isomorphic before merging** and realize three different thresholds: 4, (2+\sqrt3), and infinity respectively. For an all-ratios threshold prediction, even knowing the unlabeled tournament and its Hamiltonian path count leaves three possible answers (each has five paths). Two binary bits are necessary and sufficient as a sidecar to recover the threshold. This result is for the displayed marked identification; no natural unmarked identification is claimed.

Two other genuine but different Catalan cuts of the same cube: the rank-three layer has ({6\choose3}=20) masks, of which five are balanced-parenthesis masks in the specified bit order. And if edges (i,j) of the tetrahedron are interpreted as the six type-A3 positive-root intervals ([i,j-1]), their inclusion-poset ideals number 14 (Catalan (C_4)); this is the staircase-board bijection to Dyck paths of semilength four. Neither Catalan subset is the seam-exception hexagon.

## The arithmetic connection: 4, 27, and Catalan's equation

The usual expression is (4a^3+27b^2=-\operatorname{disc}(X^3+aX+b)); if the second term is written (27b), the cubic interpretation uses (b) for the squared coordinate. The repeated-root branch is (a=-3r^2, b=2r^3), found by eliminating (r) from the cubic and its derivative. On the integral chart (a=-3u,b=2v), the signed normal coordinate is
[
 (4a^3+27b^2)/108=v^2-u^3.
]
The chart is *forced* when the integral discriminant is ±108: reduce modulo 3 to force (3\mid a) and modulo 4 to force (2\mid b). Now [Mihăilescu's theorem](https://www.math.mcgill.ca/goren/cnta7/invited/Mihailescu.pdf) gives the nontrivial unit gap (3^2-2^3=1). The boundary cases with 0 and 1 give the remaining solutions:
- discriminant (-108): ((a,b)=(0,\pm2),(-6,\pm6),(3,0));
- discriminant (+108): ((a,b)=(-3,0)).

In particular the Catalan point gives (X^3-6X\pm6). For (	heta=\sqrt[3]{2}), put (alpha=\theta+\theta^2). Direct multiplication gives (alpha^3-6alpha-6=0) and (	heta=alpha^2-alpha-4). So the Catalan pair changes the generator of **the same order** (mathbb Z[\theta]), not the order or its discriminant. In fact the trace-zero generators of this order are exactly (pm\theta, pm(\theta+\theta^2)): all such generators have discriminant -108 in their monogenic bases, and among the six coefficient pairs just the four displayed irreducibles with discriminant -108 apply. Each is irreducible by Eisenstein at 2, and each has just one real root. Equivalently the basis determinant for (m\theta+n\theta^2) is (m^3-2n^3); this argument gives its four unit-index trace-zero pairs.

## The permutation sign and the quadratic comparison

The six permutations of three labeled roots split exactly as the seam types do: ABC, BCA, CAB are even, and the other three odd. The Vandermonde on the three pairs of roots changes by the permutation sign; its square is the discriminant. For a separable cubic over an odd finite field, applying Frobenius to those factors shows that the discriminant is a square iff Frobenius is even on the roots. This gives a literal parity dictionary (not equality of the two models). The sign distinguishes a linear-times-quadratic factorization from the two even types; split and irreducible cubic still need separate information.

At the two-heavy seam threshold (t=2+\sqrt3), the zero polynomial is (t^2-4t+1), of square class (3) through its discriminant 12. The Catalan cubic has discriminant of square class (-3). At odd primes not dividing 3 the two square tests therefore agree precisely when -1 is a square. This is a precise comparison of two quadratic readouts, not a proof that the numbers 4 and 27 govern the seam.

```js
function met(){
const pairs=[];for(let a=0;a<5;a++)for(let b=a+2;b<5;b++)pairs.push([a,b]);
const Q=[];function rec(p){if(p.length===5){Q.push(p);return;}for(let a=0;a<5;a++)if(!p.includes(a))rec([...p,a]);}rec([]);
const A=Array.from({length:64},(_,k)=>{const M=Array.from({length:5},()=>Array(5).fill(0));for(let i=0;i<4;i++)M[i][i+1]=1;
pairs.forEach(([i,j],h)=>M[k>>h&1?j:i][k>>h&1?i:j]=1);return M;});
function can(M,rev){let best=1<<15;
for(const p of Q)for(let s=0;s<=rev;s++){let k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)k=2*k+M[p[s?j:i]][p[s?i:j]];best=Math.min(best,k);}return best;}
// source-star chords are (0,2),(0,3),(0,4); doubled types occupy their bits.
const weak=k=>k>=1&&k<=6;
const rows=A.map((M,i)=>({i,unt:can(M,0),merged:can(M,1),hp:Q.filter(p=>p.slice(1).every((j,i)=>M[p[i]][j])).length,weak:weak(i)}));
return {pairs,rows,counts:[new Set(rows.map(r=>r.unt)).size,new Set(rows.map(r=>r.merged)).size], collisions:rows.filter(x=>x.weak).map(x=>[x,rows.find(y=>!y.weak&&y.unt===x.unt)??null,rows.find(y=>!y.weak&&y.merged===x.merged)??null])};
}
const x=met();if(x.counts.join()!=="12,10")throw Error("census");
const tab=x.rows.map(z=>z.merged), cats=[2,3,9];
if(!cats.every(i=>tab[i]===tab[2]&&x.rows[i].unt===x.rows[2].unt))throw Error("three thresholds");
if(x.collisions.some(z=>!z[2]))throw Error("missing merged alias");
const arcs=x.pairs.map(([i,j])=>[i,j-1]);
let ideals=0,dyck=0,middle=0;
for(let m=0;m<64;m++){
 const v=arcs.map((_,i)=>m>>i&1);
 if(arcs.every(([i,j],a)=>!v[a]||arcs.every(([k,l],b)=>!(i<=k&&l<=j)||v[b])))ideals++;
 if(v.reduce((a,b)=>a+b,0)===3){middle++;let h=0;if(v.every(b=>(h+=2*b-1)>=0))dyck++;}
}
if([ideals,middle,dyck].join()!=="14,20,5")throw Error("Catalan controls");
```
