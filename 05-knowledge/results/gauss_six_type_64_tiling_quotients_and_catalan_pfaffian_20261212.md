# The two 64-state cubes, and a four-vertex Catalan boundary

**Exact results.** The 64 two-level frozen-seam patterns and the 64 raw order-five triangular tilings are equivariantly the same *six-bit coordinate space* under a specified \(S_3\) action. Their ten-state reductions are not the same quotient. For four vertices, the eight binary path-chart tilings and their 27-state ternary enlargement carry one Pfaffian read; a repeated-root quartic comparison isolates the two Catalan tilings and has an exact 3-adic lifting law.

## 1. The six positions have two triples, not one regular orbit

In the six frozen seam words on parts \(A,B,C\), mark a one-red word by its unique red pair, and a two-red word by its unique omitted pair. Thus the positions are \((S,P),(D,P)\) for each unordered part pair \(P\). A part relabeling preserves red versus blue and permutes the three pairs simultaneously in both triples. When using chain-order notation this has a small subtlety: an odd part permutation reverses the cyclic color convention, so the renamed chain order must be reversed too. Treating the six ordinary order words as an unadorned regular \(S_3\)-orbit gives the wrong action.

The raw order-five pin positions are the six positive triples \(r+c+d=5\), namely the permutations of \((3,1,1)\) and \((1,2,2)\). Send the one-red word with pair \(P\) to the first triple type with its 3 in the omitted part; send the two-red word to the second triple type with its 1 in the omitted part. Low and high are the two bit values. This is an exact \(S_3\)-equivariant coordinate dictionary. It is not a statement that seam optimality is a tournament-isomorphism invariant.

Each seam orbit is determined by the histogram \((h_{00},h_{01},h_{10},h_{11})\) of low/high pairs at the three common labels, ordered (double,single). The entries sum to three, giving 20 orbits. Equivalently the bit-position cycle index gives \((64+3\cdot16+2\cdot4)/6=20\). Supplementing coordinate relabeling with simultaneous **level swap** pairs the histograms by \((h_{00},h_{01},h_{10},h_{11})\leftrightarrow(h_{11},h_{10},h_{01},h_{00})\). No histogram is fixed, since their sum is odd; there are ten orbits.

But this ten is not the tournament converse quotient. The fiber histograms on the same 64 raw words differ:

| Quotient used | Fiber size : number of fibers |
|---|---|
| coordinate \(S_3\) | \(1:4,\ 3:12,\ 6:4\) |
| coordinate \(S_3\) and level swap | \(2:2,\ 6:6,\ 12:2\) |
| actual 5-vertex tournament isomorphism and converse | \(1:2,\ 2:1,\ 3:1,\ 5:1,\ 9:2,\ 10:1,\ 11:1,\ 13:1\) |

The last row is obtained by fixing a directed spanning path, assigning its six remaining arcs, and testing all vertex permutations and the converse. Thus the equal ten does not extend to a bijection preserving fibers. In particular the raw level swap pairs every word in its orbit, while many converse-merged tournament fibers are odd.

### What the physical seam cost forgets

Using [the exact two-level physical formula](https://github.com/eliottcassidy2000/math/blob/431611e270a9eef3914ba20f618df2c0591f4948/05-knowledge/results/euler_erdos151_physical_two_level_seams_all_ratios_20261212.md) with low level \(u\) and high \(v>u\), the 20 coordinate orbits give **19 different red-cost polynomials**. The sole collision is between histograms \((0,2,1,0)\) and \((1,1,0,1)\). In words: two singleton-only high labels and one double-only high label cost the same as one low label, one singleton-only high label and one label where both are high. Both have seam excess \(u^2+uv\), three high types in total and one high double type. The readout loses the overlap bit there, not merely a bit label.

## 2. The four-vertex matrix gives a genuine 27-state chart

Fix the directed chain on four vertices, with skew entries \(S_{12}=S_{23}=S_{34}=1\) (vertex labels in this calculation are 1–4). The three free arcs are \(x=S_{13}, y=S_{14}, z=S_{24}\). Binary tournaments use \(\{-1,1\}^3\); allowing one third antisymmetric weight, zero, gives a literal \(3^3=27\) chart, here viewed over \(\mathbf F_3\). This is a 27-state chart **on four vertices**, not a count of tournaments on 27 vertices.

The Pfaffian and the quartic readout are
\[
 p=1-xz+y,\qquad s=3+x^2+y^2+z^2,\qquad
 \det(tI-S)=t^4+st^2+p^2.
\]
Here \(s\) denotes a scalar square sum, not a seam population. Each Pfaffian value modulo 3 has exactly nine states: choose \(x,z\) freely and solve for \(y\). Over the integers, the exact squared defects are
\[
 s-2p=(x+z)^2+(y-1)^2,\qquad
 s+2p=4+(x-z)^2+(y+1)^2.
\]
So the nonzero repeated-root branch, with \(s=2|p|\), is exactly \(z=-x,\ y=1\). On this line \(p=x^2+2\). In the binary cube, it is exactly two states, with \(p=3\); the other six have \(|p|=1\). The two exceptional tournaments are a directed triangle with a source or a sink attached. In that sense \(3^2-2^3=1\) picks out one geometric boundary of the four-vertex cube. More precisely, among the integral repeated-root deformations the condition \(p^2-q^3=1\) with \(q>1\) selects exactly \(x=\pm1,\ q=2\) by [Mihăilescu's theorem](https://www.math.mcgill.ca/goren/cnta7/invited/Mihailescu.pdf). This uses the theorem, rather than trying to prove it by a tournament count.

## 3. The actual cubic \(4/27\) comparison

The cubic resolvent of the even quartic is
\[
 R(Y)=(Y-s)(Y^2-4p^2).
\]
Indeed the three pair-product sums of the quartic's roots are \(s,2p,-2p\), up to ordering. Depressing the cubic writes it as \(U^3+A U+B\), with
\[
 A=-s^2/3-4p^2,\qquad B=-2s^3/27+8sp^2/3,\qquad
 -4A^3-27B^2=16p^2(s^2-4p^2)^2.
\]
The usual \(4a^3+27b^2\) is present exactly; if \(b\) denotes the squared constant coefficient, it reads \(4a^3+27b\). For binary weights \(s=6\). The ordinary states give \(U^3-16U\); the Catalan states give \(U^3-48U+128=(U-4)^2(U+8)\). Thus 4 and 27 are discriminant coefficients here, whereas four vertices and 27 ternary chart states have their separate combinatorial definitions.

At the prime 3 the sum-of-two-squares defect has an exact integral thickness. Write \(u=x+z,\ v=y-1\). Then
\[
 v_3(s-2p)=2\min(v_3(u),v_3(v))
\]
unless both coordinates vanish, because a nonzero square modulo 3 cannot cancel another square. For residues modulo \(3^N\), the count satisfying \(3^k\mid(s-2p)\) is \(3^{3N-2\lceil k/2\rceil}\), for \(0\le k\le2N\). If in addition \(3^\ell\mid p\), with \(k,\ell\ge1\) and \(\ell\le N\), the exact joint count is
\[
 2\cdot3^{3N-2\lceil k/2\rceil-\ell}.
\]
For each allowed \(u,v\), the condition is \(x^2-ux+(2+v)=0\bmod3^\ell\). It has two simple roots modulo 3, \(x=\pm1\), with unique lifts because \(2x-u\) is a unit. In particular the two true-tournament Catalan states are the intersections at the first ternary level, while the deeper local intersection has two Hensel branches; their limiting equations \(x^2=-2\) have no integral solution. The signed overlap and its congruence thickness say more than the first determinant read alone. This is a finite/integral dictionary, not a construction of an absolute shtuka.


## Links back to the older designs

The [marked four-vertex pants](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md) already singles out the free edge 14 as the closing bit, with edges 13 and 24 as the two leg bits. In this notation the Pfaffian reads the two legs as the product \(xz\), then reads the closing bit linearly. For \(x=z=1\), the two possible closing signs \(y=\pm1\) have \(p=\pm1\), and the entire characteristic polynomial agrees. So the determinant/cubic read really does forget a marked pants bit; the signed Pfaffian retains it.

The [old 8–9 black-line switch](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/metagraph_catalan_89_switch_20261201/README.md) compares bundle totals with opposite unit gaps in the two products; here eight is the size of a path chart and nine is an exceptional determinant, not a bundle size. The [dyadic twin-prime gate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/dyadic_twin_gate_catalan_moore_20261205/README.md) explains why the nearby \(24,25\) square jump does not count: no cube/power condition on 24. Finally the [quartic-to-cubic resolvent comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/monogenic_pentagon_resolvent_20261128/README.md) is literal here at the discriminant and still leaves a signed lifting question. These are separate realizations of the numerical pattern.

## Exact replay

The code checks both quotient fiber histograms, all seam polynomials, the Pfaffian states, and the joint 3-adic counts through modulus \(3^4\).
~~~js
const R=n=>Array.from({length:n},(_,i)=>i), pairs=[[3,1],[0,5],[4,2]];
const A=new Map(), B=new Map(), pol=new Map();
for(let s=0;s<64;s++){
 let h=[0,0,0,0];for(let [d,b] of pairs)h[2*(s>>d&1)+(s>>b&1)]++;
 let k=h.join(""),l=[k,h.slice().reverse().join("")].sort()[0];
 A.set(k,(A.get(k)??0)+1);B.set(l,(B.get(l)??0)+1);
 const a=i=>1+(s>>i&1), q=[[1,2,0],[2,5,3],[1,5,4]].map(([i,j,k])=>{
  let v=[0,0,0],x=a(i),y=a(j),z=a(k);v[x+y-2]++;v[Math.min(x,y)+z-2]++;return v;
 }).sort((x,y)=>x[2]-y[2]||x[1]-y[1])[0];
 let d=h[2]+h[3],b=h[1]+h[3],t=d+b;
 let coeff=[(6-t)**2+q[0],2*t*(6-t)+q[1],t*t+q[2],3-d,d].join();
 if(!pol.has(coeff))pol.set(coeff,new Set());pol.get(coeff).add(k);
}
const hist=M=>{let p={};for(let n of M.values())p[n]=(p[n]??0)+1;return JSON.stringify(p);};
if(hist(A)!=='{"1":4,"3":12,"6":4}'||hist(B)!=='{"2":2,"6":6,"12":2}'||pol.size!==19||
 [...pol.values()].filter(x=>x.size>1).map(x=>[...x].sort().join()).join()!=="0210,1101")throw Error("coordinate census");
const E=R(5).flatMap(i=>R(5).filter(j=>j>i).map(j=>[i,j])), id=new Map(E.map(([i,j],k)=>[5*i+j,k])), P=[];
function perm(a){if(a.length===5)P.push(a);else for(let i of R(5))if(!a.includes(i))perm([...a,i]);}
perm([]);
const Q=new Map(),free=E.filter(([i,j])=>j>i+1);
for(let b=0;b<64;b++){
 let u=free.reduce((m,[i,j],k)=>m|((b>>k&1)<<id.get(5*i+j)),0),v=1024;
 for(let p of P){let w=0;E.forEach(([i,j],k)=>{let a=p[i],b=p[j];w|=(((u>>id.get(5*Math.min(a,b)+Math.max(a,b))&1)^+(a>b))<<k);});v=Math.min(v,w,1023^w);}
 Q.set(v,(Q.get(v)??0)+1);
}
if(hist(Q)!=='{"1":2,"2":1,"3":1,"5":1,"9":2,"10":1,"11":1,"13":1}')throw Error("genuine converse census");
let bin={},ter=[0,0,0];
for(let x of [-1,1])for(let y of [-1,1])for(let z of [-1,1]){let p=(1-x*z+y)**2;bin[p]=(bin[p]??0)+1;}
for(let x of R(3))for(let y of R(3))for(let z of R(3))ter[((1-x*z+y)%3+3)%3]++;
if(JSON.stringify(bin)!=='{"1":6,"9":2}'||ter.join()!=="9,9,9")throw Error("four-vertex chart");
const v=x=>{if(x===0)return 100;let r=0;while(x%3===0){x/=3;r++;}return r;};
for(let N=1;N<=4;N++){
 let a=3**N,D=R(2*N+1).map(()=>R(N+1).map(()=>0));
 for(let x=0;x<a;x++)for(let y=0;y<a;y++)for(let z=0;z<a;z++){
  let k=Math.min(2*N,v((x+z)**2+(y-1)**2)),l=Math.min(N,v(1-x*z+y));D[k][l]++;
 }
 for(let k=0;k<=2*N;k++)for(let l=0;l<=N;l++){
  if(k===0&&l)continue;
  let n=0;for(let i=k;i<=2*N;i++)for(let j=l;j<=N;j++)n+=D[i][j];
  if(n!==(l?2:1)*3**(3*N-2*Math.ceil(k/2)-l))throw Error("lifting count");
 }
}
console.log({coordinate:hist(A),levelSwap:hist(B),actualConverse:hist(Q),polynomials:pol.size,bin,ter});
~~~
