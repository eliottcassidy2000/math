# Two six-bit cubes, a 27-state quotient, and a Catalan cubic read by tournaments

This separates three statements: a marked cube bijection, an exact failure of an unmarking, and a separate cubic Frobenius construction. It does not infer a theorem from matching numbers.

## A rooted tetrahedron makes the seam formula and its 64 masks explicit

The [size-five tiling archive](https://github.com/eliottcassidy2000/math/blob/273126d184503acec170f8d6cb8ac248abb165aa/04-computation/tiling_skeleton_n5.py) fixes a Hamilton spine. Its six free chords, in archived order, are 20,30,31,40,41,42 using zero-based endpoints. Flipping one chord is one cube edge. On the seam, each of its six word types chooses a low or high population (treat these as named parameters even when the numerical values coincide). Changing one choice is one cube edge of the parameter space, not one physical red edge.

Use the seam order (a,b,c,d,e,f)=(ABC,ACB,BAC,BCA,CAB,CBA). Give the rooted tetrahedron three spokes a,d,e, and assign the opposite edges f,b,c respectively. In [Gauss's physical formula](https://github.com/eliottcassidy2000/math/blob/07ae1099a4eee85d02361b9cf0b05bcd3fda8d41/05-knowledge/results/gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md), the three candidate extras are exactly the three choices of a nonroot vertex: multiply the two incident triangle-edge populations and add the spoke population times their minimum. [Euler's extension](https://github.com/eliottcassidy2000/math/blob/431611e270a9eef3914ba20f618df2c0591f4948/05-knowledge/results/euler_erdos151_physical_two_level_seams_all_ratios_20261212.md) works on all two-level rays.

There is a compatible identification of the marked tiling chords: send (a,f) to (20,30), (d,b) to (42,41), (e,c) to (31,40). Taking the converse and reversing the named Hamilton spine together exchanges the first two pairs and fixes the third. It matches transposing the first two nonroot tetrahedron vertices. This models that involution and the cube adjacency. It does not claim all tetrahedral permutations are physical relabelings of the spine.

Forget *which* edge was heavy in each opposite pair and keep only its occupancy 0,1,2. This gives **27** words, with fiber size 2^(number of 1s). The seam's six eventual sampler failures are exactly the nonempty proper subsets of the three spokes, by the [two-level envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md). Each of the three size-two occupancy fibers of weight one contains one failing mask; so does each of the three size-four fibers with two 1s. No other fiber contains a failure. Here "eventual" means beyond that mask's exact ratio threshold.

The same loss is visible in the tournament. Heavy a alone and heavy f alone have the same occupancy (1,0,0); the first is an eventual sampler failure, the second never fails. The corresponding one-bit tilings have Hamilton-path counts **3** and **5**, respectively. In this explicit identification, Hamilton-path count varies within **17 of the 27** fibers. Neither read descends through this unmarking.

## A literal 4- and 27-vertex Frobenius dictionary for the cubic

For a monic depressed cubic f(X)=X³+aX+b the polynomial discriminant is −(4a³+27b²). If the second variable denotes the square of the constant term, this is the user's linear notation in that variable. The elliptic Weierstrass discriminant for Y²=f(X) is 16 times this polynomial discriminant.

Over a field F_q of odd characteristic where f is separable, choose a cyclic orientation on its three geometric roots and append one fixed sink. This makes a marked **four-vertex tournament**. The Frobenius permutes the roots. It preserves the cyclic orientation exactly when its permutation is even, equivalently when the discriminant is a square in F_q: the product of the three root differences changes by the permutation sign and its square is the discriminant. In the nonsquare case it reverses the root triangle but still fixes the spokes into the sink.

For an exact **27-vertex tournament**, take all ordered triples of roots and orient by the cyclic orientation at the *first differing* coordinate (the threefold lexicographic power). Diagonal Frobenius preserves every arc if it is even and reverses every arc if odd. Its fixed-vertex count is the cube of the number of rational roots. Thus the complete splitting status has a short matrix read: trace of the induced 27-by-27 permutation matrix is **27, 1, or 0** for Frobenius cycle type 1+1+1, 1+2, or 3. In particular the four-vertex orientation alone cannot distinguish the two even types. A choice of root cycle is a mark; the parity and trace are independent of that choice. The two ternary 27-word charts have different meanings and the lexicographic tournament requires a coordinate order.

## Catalan supplies a concrete discriminant slice

[Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) identifies 3²−2³=1 as the unique adjacent pair of positive nontrivial powers, and in particular solves the square–cube slice. More generally, setting a=−3u and b=2v gives 4a³+27b²=108(v²−u³). Therefore the Catalan pair (u,v)=(2,3) gives f(X)=X³−6X+6, polynomial discriminant −108 and Weierstrass discriminant −1728. Cardano's r+s substitution has rs=2 and {r³,s³}={−2,−4}; the splitting field is Q(cuberoot(2),ζ₃). The Catalan condition fixes the quadratic subfield read, while a cubic residue test is still needed to distinguish the two even splitting types.

Explicitly for primes p≥5: if p≡2 mod3 there is one root (unique cubes give a rational root and the discriminant is nonsquare). If p≡1 mod3 the cubic splits completely exactly when 2 is a cube, and otherwise has no roots. To see the latter claim, ζ₃ is in F_p; if all roots lie there, their discrete Fourier combinations recover the Cardano roots r,s, since 3 is invertible. If one but not all were rational, Frobenius would be a transposition, excluded by the square discriminant. The prime-5 root is 3, prime 7 has none, and prime 31 has roots 6,11,14. Consequently the 27-vertex traces are 1,0,27 respectively. This toy cubic is bad at 2 and 3; the vertex counts 4 and 27 are not instructions to reduce the cubic over fields of those sizes.

### Same discriminant, different reads on one third of primes

[Lagrange's centered tournament cubic](https://github.com/eliottcassidy2000/math/blob/89012dc72a3362d04689a243cb9f74da5dd7f1d9/05-knowledge/results/lagrange_64_seam_tetrahedron_catalan_discriminant_20261212.md) at one directed triangle is X³+3X. Its discriminant is also −108, so its four-vertex parity read agrees with the Catalan cubic at every p≥5. But its rational root 0 and factor X²+3 give three roots at every p≡1 mod3 and one at p≡2 mod3. The Catalan cubic has zero roots exactly at p≡1 mod3 with 2 not a cube. At p=7 the two 27-vertex traces are therefore 27 and 0. They differ at exactly the three-cycle primes in the S₃ splitting field of X³−2 (Eisenstein and nonsquare discriminant). By [Chebotarev's theorem](https://www.jmilne.org/math/CourseNotes/ANT300.pdf#page=148), those primes have density 2/6=1/3. This is a statement about the two specific cubics, not about arbitrary same-discriminant polynomials.

The reusable next step is a marked local screen for nearby (v²-u³=k): record square class (orientation) and cubic splitting (fixed words) separately. This compares curves on a signed discriminant slice, not a new proof of Catalan or a claim that its integer uniqueness follows from local profiles.

```js
const pop=x=>x.toString(2).replace(/0/g,"").length;
const D=25, opposite=[[0,5],[3,1],[4,2]];
const Q=new Map();
for(let x=0;x<64;x++){
 const y=opposite.map(([a,b])=>(x>>a&1)+(x>>b&1)).join("");
 const prev=Q.get(y)??[0,0];
 prev[0]++;prev[1]+=+(x!==0&&x!==D&&(x&D)===x);Q.set(y,prev);
}
if(Q.size!==27||[...Q].some(([s,[n,k]])=>n!==2**s.split("").filter(x=>x==="1").length||
 k!==+(s.includes("1")&&!s.includes("2")&&s!=="111")))throw Error("mask census");
const W=Array.from({length:27},(_,i)=>[1,3,9].map(p=>Math.floor(i/p)%3));
function edge(a,b){const j=a.findIndex((x,i)=>x!==b[i]);return (b[j]-a[j]+3)%3===1;}
const sigma=[[0,1,2],[0,2,1],[1,2,0]];
const counts=sigma.map((s,t)=>{
 const u=W.map(a=>a.map(x=>s[x]));let f=0;
 for(let i=0;i<27;i++){
 if(W[i].every((x,j)=>x===u[i][j]))f++;
 for(let j=0;j<i;j++)if(edge(W[i],W[j])===(edge(u[i],u[j])===(t===1)))
 throw Error("orientation");
 }
 return f;
});
if(counts.join()!=="27,1,0")throw Error("fixed points");
function pow(a,k,p){let x=1;for(;k;k>>=1,a=a*a%p)if(k&1)x=x*a%p;return x;}
const totals={0:0,1:0,3:0}, selected={};
for(let p=5;p<1000;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
 const roots=Array.from({length:p},(_,i)=>i).filter(x=>(x*x*x-6*x+6)%p===0);
 const k=p%3===2?1:pow(2,(p-1)/3,p)===1?3:0;
 if(roots.length!==k)throw Error("cubic root count");
 totals[k]++;
 if([5,7,31].includes(p))selected[p]=roots;
}
const ch=[[2,0],[3,0],[3,1],[4,0],[4,1],[4,2]],CP=[[0,1],[5,4],[2,3]];
function hp(x){
 const A=Array.from({length:5},()=>Array(5).fill(0));
 for(let i=1;i<5;i++)A[i][i-1]=1;
 ch.forEach(([a,b],i)=>{if(x>>i&1)A[b][a]=1;else A[a][b]=1;});
 function run(last,used){
  if(used===31)return 1;
  let z=0;for(let j=0;j<5;j++)if(!(used>>j&1)&&(last===-1||A[last][j]))z+=run(j,used|1<<j);
  return z;
 }
 return run(-1,0);
}
const H=Array.from({length:64},(_,i)=>hp(i));
const irev=[5,4,2,3,1,0], rev=x=>irev.reduce((p,i,j)=>p+(x>>i&1)*2**j,0);
const moves=Array.from({length:64},(_,i)=>i).filter(i=>H[i]!==H[rev(i)]);
const R={};for(let i=0;i<64;i++){
 const c=CP.map(([a,b])=>(i>>a&1)+(i>>b&1)).join("");(R[c]??=new Set()).add(H[i]);
}

if(moves.length || H[1]!==3 || H[2]!==5 || Object.values(R).filter(a=>a.size>1).length!==17)
 throw Error("tiling census");
console.log({masks:64,occupancies:Q.size,hamiltonVaryingFibers:17,totals,selected,counts});
```

The finite check compares 64 masks, three diagonal permutation classes on the word tournament, all 64 archived chord orientations, and root counts at the 166 primes from 5 through 997.
