# Three marked bridges: the two 64s, four vertices in Paley 27, and the Catalan cubic
December 12, 2026. In response to Eliott's proposal, this keeps the literal structure separate from coincidences. The two 64s agree as marked cubes and under two named operations; a further count of ten is provably *not* the same quotient. The tournament and number-theory comparisons then use actual Frobenius and discriminant maps.

## 1. The seam and the five-site metagraph share reflection and complement

In [the five-site metagraph](metagraph_parity_views_20261203/README.md) the six free chords on a marked directed spine are 02, 03, 04, 13, 14, 24. The line involution complements all six bits. Positional reflection swaps 02↔24 and 03↔14 and fixes 04 and 13.

In [the six-type seam](ramanujan_erdos151_full_seam_physical_all_two_level_populations_20261212.md), write a,b,c,d,e,f for ABC, ACB, BAC, BCA, CAB, CBA. Use one bit per choice of heavy status. Reflect the part names A↔C and reverse the order word. This preserves the doubled types a,d,e and singleton types b,c,f; it swaps d↔e and b↔c, and fixes a and f. Thus the dictionary

    a=04,  b=03,  c=14,  d=02,  e=24,  f=13

is an isomorphism of the **marked six-cubes**, including single-bit moves, reflection, and bit complement. The correspondence has choices; no preferred spine-to-seam labelling is claimed. Complement on the seam means interchanging the low/high marks on every type, not preserving the optimization objective.

Consequences: both cubes have 32 complement lines, eight reflection-fixed lines (blue), and 20 orbits under reflection and complement together. The six potentially underpriced masks in the [sharp sampled envelope](shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md) are exactly the nonempty proper subsets of the doubled trio with no heavy singleton. Those six mark six distinct metagraph lines: two blue and four black. The blue ones are the unique fixed mask in each of the one-heavy and two-heavy regimes. The other endpoint of each such line is not an exceptional mask. This is a matching of marked data, not a derivation of seam cost from a tournament's Hamilton path count.

Hardy's opposite-pair ternary read keeps the sums on (a,f),(d,b),(e,c), producing 27 words. Reflection now swaps two coordinates; complement acts by digitwise j↦2−j. Their fixed-point counts are 9 and 1, and their composite fixes 3, so the quotient has (27+9+1+3)/4=10 states. The five-site converse-merged metagraph also has **ten** tournament nodes. They cannot be identified by this map: the binary-to-ternary quotient has fiber sizes 2,2,4,4,4,8,8,8,8,16, all even; eight of the metagraph's ten merged nodes have odd tiling fibers. This is a concrete limit on the numeric match.

## 2. The genuine order-four and order-27 links

Take the four abstract vertices of K₄. The action of S₄ on its three opposite-edge pairings is the quotient S₄→S₃, with kernel the Klein four group. Its parity is exactly the vertex-permutation parity, since a transposition swaps two pairings. This is literally the cubic resolvent action: if four distinct quartic roots are x₁,…,x₄, associate x₁x₂+x₃x₄ to their first pairing and similarly to the other two. The differences between these three numbers are products of pairs of quartic root differences, so their cubic discriminant equals the quartic discriminant. A directed 3-cycle on the pairings records exactly the even permutations: odd permutations reverse it. This is an action on a marked order-four carrier, not a claim about automorphisms of every four-vertex tournament.

Ramanujan observed the roots of x³−x+1 in the Paley tournament of order 27. In fact **all eight monic irreducible cubics over F₃ have a canonical directed root triangle there**. Orient x→y when y−x is a nonzero square in F₂₇. Frobenius x↦x³ preserves squares and cyclically permutes the three roots, hence the root tournament cannot be transitive. An even sharper dictionary keeps the common copy of F₃: for a scalar s∈F₃ and any root α,

    s → α   iff   Norm(α−s)=−f(s)=1   iff   f(s)=−1.

The first iff uses that a nonzero element of F₂₇ is square exactly when its norm to F₃ is 1. Thus each scalar is either a source to all three roots or a sink from all three. Evaluating a monic cubic at 0,1,2 bijects its three free coefficients with F₃³; irreducibility means none of the three evaluations is zero. Therefore the eight possible source/sink words occur **exactly once**. In particular adding the scalar 0 gives four directed triangles with a marked source and four with a marked sink. For the smooth elliptic curve y²=f(x), the four marked vertices encode its four 2-torsion points over F₂₇, with 0 the label for the identity rather than a root coordinate. Modulo directed cyclic rotations of the marked scalar triangle, the eight six-vertex patterns reduce to four.

## 3. The Catalan bridge fixes the discriminant but loses uniqueness

For the depressed cubic x³+Ax+B, the discriminant is −4A³−27B² (the square on the constant coefficient matters). For a positive integer square-minus-cube solution s²−t³=1 with s,t>1, put A=−3t, B=−2s. Then the cubic

    x³−3tx−2s

has discriminant −108, because 4A³+27B²=108(s²−t³). At the actual Catalan point (s,t)=(3,2) this is x³−6x−6.

There is a useful exact bridge to the old cubic norm route. If s is even, s−1 and s+1 are coprime odd cubes and cannot differ by two. If s is odd, their gcd is 2; the odd valuations in each factor are multiples of three, and the two 2-adic valuations are 1 and 2 modulo three. Thus, in some order, s−1 and s+1 are 2u³ and 4v³, and

    s=u³+2v³,  t=2uv,  u³−2v³=±1.

Conversely those positive norm solutions give square-cube solutions. For θ=u∛2+v(∛2)², the change-of-basis determinant from (1,θ,θ²) to (1,∛2,(∛2)²) is u³−2v³. Therefore **every hypothetical solution yields the same cubic order** Z[∛2], not just the same discriminant. Its polynomial is x³−3tx−2s. Away from primes 2 and 3 the factorization type is consequently that of x³−2: one root and an irreducible quadratic for primes p≡2 mod 3; for p≡1 mod 3 it splits or is irreducible according as 2 is or is not a cube modulo p. This proves why the local Frobenius comparison alone cannot recover the Catalan integer solution: it is identical for all candidates in the reduction. In particular the Catalan cubic modulo 3 is a *repeated-root* cubic, not one of the Paley root triangles above.

The [September Zsigmondy triad](collatz_mod6_20260917_zsigmondy_triad.md) supplies a separate exact echo: 2³+1=3² makes 2⁶−1=63=3²·7, whose primes have orders 2 and 3 for base 2, not 6. The Pell sampler gaps use a real quadratic norm; this Catalan reduction uses a cubic norm unit with a coefficient forced to zero. Those norm mechanisms are comparable, but there is no asserted identification of their solutions or a new proof of [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048).

## Replay

The code checks the 64-state maps, the six marked lines, the entire Paley-27 evaluation classification, and 2,500 instances of the norm/discriminant identity. The cited proof, not the finite range, establishes the integer reduction.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
const perm=(x,p)=>p.reduce((s,j,i)=>s|((x>>i&1)<<j),0);
const R=[0,2,1,4,3,5], T=Array.from({length:64},(_,i)=>i);
const failed=x=>(x&38)===0&&[1,2].includes(pc(x&25));  // singleton b,c,f; double a,d,e
let failures=0,blue=0;const big=new Set(),small=new Map();
const tern=x=>[0,3,4].map((j,i)=>(x>>j&1)+(x>>[5,1,2][i]&1));
for(const x of T){
 const r=perm(x,R),c=x^63,z=r^63;
 big.add(Math.min(x,r,c,z));
 if(failed(x)){failures++;if(x===r)blue++;if(failed(c))throw Error('line');}
 const key=[x,r,c,z].map(q=>tern(q).join('')).sort()[0];
 small.set(key,(small.get(key)??0)+1);
 if(failed(x)!==failed(r))throw Error('equivariance');
}
if(big.size!==20||small.size!==10||[...small.values()].some(x=>x%2)||failures!==6||blue!==2)throw Error('seam');
const mod=x=>(x%3+3)%3, digs=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3],enc=a=>a.reduce((s,x,i)=>s+mod(x)*3**i,0);
const add=(x,y,s=1)=>enc(digs(x).map((a,i)=>a+s*digs(y)[i]));
function mul(x,y){const z=[0,0,0,0,0];digs(x).forEach((a,i)=>digs(y).forEach((b,j)=>z[i+j]+=a*b));
 for(let i=4;i>=3;i--){z[i-2]+=z[i];z[i-3]-=z[i];}return enc(z.slice(0,3));}
const pow=(x,n)=>{let y=1;for(;n;n--)y=mul(x,y);return y;};
const arc=(x,y)=>pow(add(y,x,-1),13)===1;
const words=new Set();let src=0,snk=0;
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const f=x=>add(add(add(pow(x,3),mul(a,pow(x,2))),mul(b,x)),c);
 const w=[0,1,2].map(f);if(w.includes(0))continue;words.add(w.join(''));
 const rr=Array.from({length:27},(_,x)=>x).filter(x=>f(x)===0);
 if(rr.length!==3||rr.some(x=>rr.filter(y=>arc(x,y)).length!==1))throw Error('cycle');
 for(let s=0;s<3;s++)if(rr.some(x=>arc(s,x)!==(w[s]===2)))throw Error('norm');
 if(w[0]===2)src++;else snk++;
}
if(words.size!==8||src!==4||snk!==4)throw Error('paley');
let arithmetic=0;
for(let u=1;u<=50;u++)for(let v=1;v<=50;v++){
 const t=2n*BigInt(u*v),a=BigInt(u)**3n,b=2n*BigInt(v)**3n,s=a+b,N=a-b;
 if(s*s-t*t*t!==N*N||4n*(-3n*t)**3n+27n*(-2n*s)**2n!==108n*N*N)throw Error('norm identity');
 arithmetic++;
}
console.log({tilingSymmetryOrbits:big.size,ternarySymmetryOrbits:small.size,evenTernaryFibers:[...small.values()].sort((a,b)=>a-b),failures,blue,paleyWords:words.size,src,snk,arithmetic});
```
