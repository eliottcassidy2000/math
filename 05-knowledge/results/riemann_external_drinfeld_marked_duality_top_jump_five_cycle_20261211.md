# A rank-five Drinfeld pentagon recovered from two integral filtration reads

The owner-linked [Drinfeld stabilization proof](https://itsdavis.com/solved-conjectures/results/micheli-papikian-drinfeld-isogeny-stabilization/proof/) proposes exact trace duality for supersingular Drinfeld Hom lattices; the [original Micheli–Papikian paper](https://arxiv.org/abs/2604.17080) supplies the successive-minimum formulation and the stabilization problem. The catalogue has a written proof with a computational audit, not a Lean formalization. The application below is conditional on that theorem in full generality; the explicit rank-five example and its complement identities are also checked directly.

## Recover the missing twist in two reads

At rank r and characteristic prime of degree d, let L=(r−1)d and F be q^d coefficient Frobenius. The paired Hom system for (phi,psi) is (psi,F^(-1)phi), not the ordinary reversal. Under the written duality its increasing minima e_i and e'_i satisfy

    e_i+e'_(r²+1−i)=L.

Define m_s(phi,psi) as the dimension over F_q of Hom of tau-degree at most s, with m_s=0 for negative s. In the normed A-lattice formula, every minimum e contributes max(0,1+floor((s−e)/r)). Thus the shift difference m_s−m_(s−r) counts minima at most s. Two reads below the stabilization ceiling recover the twist by

    T_(phi,psi) = r²−m_(L−1)(phi,psi)+m_(L−r−1)(phi,psi)
                = number of e_i=L
                = m_0(psi,F^(-1)phi).

A nonzero degree-zero morphism is a scalar isomorphism, so on geometric isomorphism classes the support of T is the graph of F^(-1). The nonzero weight is the dimension over F_q of the scalar endomorphisms (including zero): for phi_T=theta+sum g_i tau^i it equals gcd{i:g_i nonzero}, since a nonzero scalar must be fixed by each such q^i Frobenius. Any normalized modules with phi_P=psi_P=tau^(rd) have all their intertwiner coefficients in F_(q^(rd)), by commuting with that common tau-power. Thus the finite example tests the geometric Hom spaces, not only an artificially restricted set of morphisms.

## A concrete five-cycle and its twisted pair involution substitute

Take q=2, r=5, P=T²+T+1. Use F_1024=F_2[x]/(x^10+x³+1), recording a field element by the little-endian bitmask of its polynomial. The normalized phi_T has coefficients

    (236,2,8,179,84,1)

from tau^0 through tau^5. Its P-action is exactly tau^10, so it is supersingular. In this normalization F raises coefficients to fourth powers. The sequence of g_1^31 invariants is (155,997,699,224,456), then repeats. This invariant is preserved by geometric scalar isomorphisms because the top coefficient is 1 and the scalar satisfies c^31=1. Hence there are five distinct marked phases.

Exact linear equations u phi_T=F^i(phi)_T u over the bit basis give the dimensions m_0 through m_8:

    i=0: 1 2 5 10 15 20 25 30 35
    i=1: 0 0 5 10 15 20 25 30 35
    i=2: 0 1 5 10 15 20 25 30 35
    i=3: 0 0 5 10 15 20 25 30 35
    i=4: 0 2 6 10 15 20 25 30 35

Every row has the same stabilized dimension. Yet 25−m_7+m_2 is (0,0,0,0,1), selecting phase 4, the inverse twist. Coefficient Frobenius supplies the other four rows, so the read recovers a directed pentagon. It is an actual field pentagon, not a model drawn to resemble one.

More generally the pairing map J(x,y)=(y,F^(-1)x) has J²=(F^(-1)x,F^(-1)y). On ordered pairs within one twist orbit of length l, its action on offsets is h→−h−1. If l is odd, the unique fixed offset (l−1)/2 gives one l-cycle of ordered pairs, because this offset is coprime to l; the other offsets give (l−1)/2 cycles of length 2l. If l is even everything is in l/2 cycles of length 2l. Between two distinct twist orbits of lengths l,m (include both directions), there are gcd(l,m) cycles of length 2 lcm(l,m). In our example the 25 ordered pairs are two decagons and one pentagon; the fixed offset 2 has a forced palindromic profile. This cannot be read as naive transpose, which has order at most two.

The [Petersen nonbacktracking carrier](riemann_external_ihara_bridge_petersen_integral_crystalline_level11_20261211.md) is a distinct local comparison: it retains a primitive line and an index in a characteristic-zero integral lattice, whereas the present construction recovers a Frobenius move from an actual function-field norm filtration. Specifying these different missing data is useful for an absolute-shtuka test. Neither construction glues them together or provides an absolute Frobenius.

## Standalone replay (JavaScript)

```js
const out=(()=>{
const F=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&1024)a^=1033;}return z;};
const pow=(a,n)=>{let z=1;while(n){if(n&1)z=F(z,a);a=F(a,a);n>>=1;}return z;};
const C=(a,b)=>{let z=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]^=F(x,pow(y,2**i))));return z;};
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)^(b[i]||0));
const phi=[236,2,8,179,84,1];const twists=[phi];for(let j=1;j<=5;j++)twists.push(twists.at(-1).map(x=>pow(x,4)));
function dim(f,g,s){const E=new Map();for(let j=0;j<=s;j++)for(let k=0;k<10;k++){let u=Array(s+1).fill(0);u[j]=1<<k;let v=add(C(u,f),C(g,u)).reduceRight((a,x)=>(a<<10n)+BigInt(x),0n);while(v){let b=v.toString(2).length-1;if(!E.has(b)){E.set(b,v);break;}v^=E.get(b);}}return 10*(s+1)-E.size;}
let m=twists.slice(0,5).map(g=>Array.from({length:9},(_,s)=>dim(phi,g,s)));
let mins=m.map(row=>row.flatMap((a,i)=>Array(a-(row[i-1]||0)-(row[i-5]||0)+(row[i-6]||0)).fill(i)));
return {field:[1023,341,93,33].map(n=>pow(2,n)),P:add(add(C(phi,phi),phi),[1]),j:twists.map(x=>pow(x[1],31)),m,mins,T:m.map(x=>25-x[7]+x[2])};
})();
if(JSON.stringify(out.field)!=="[1,237,713,620]")throw Error("field order");
if(out.P.length!==11||out.P[10]!==1||out.P.slice(0,10).some(Boolean))throw Error("P action");
if(new Set(out.j.slice(0,5)).size!==5||out.j[0]!==out.j[5])throw Error("orbit");
if(out.T.join(",")!=="0,0,0,0,1")throw Error("read");
for(let i=0;i<5;i++){
 if(out.mins[i].length!==25)throw Error("minimum count");
 if(out.mins[i].some((x,j)=>x+out.mins[4-i][24-j]!==8))throw Error("complement");
}
console.log(out);
```

The field order test shows the element x has order 1023=3·11·31 in the 1024-element quotient; its powers exhaust the nonzero elements and certify that the quotient is a field. The twist orbit and all five complement equations are exact finite checks.


## The pentagon's two golden Fourier branches really do glue at 5

Take the recovered five classes, with their **actual** cyclic twist F. Their disjoint-pair graph is Petersen, without asserting that any small-degree isogenies themselves are its edges. On the five-label permutation lattice, the trace-zero sublattice is the augmentation ideal of Z_5[F]/(F^5−1). Multiplication by F−1 identifies it with

    Z_5[X]/Phi_5(X),     Phi_5(X)=X^4+X³+X²+X+1.

These are the four nonconstant Fourier coordinates from the [Clebsch pentagon](riemann_clebsch_petersen_pentagonal_contact_and_hodge_golden_defect_20261211.md), now kept integrally. Set K=Q_5(sqrt(5)), with uniformizer pi=sqrt(5), and put a=(−1+pi)/2, b=(−1−pi)/2. Over O_K one has

    Phi_5 = f_a f_b,       f_t=X²−tX+1.

These are precisely the two conjugate Fourier modes ±1 and ±2. After X=1+Y, each f_t is Eisenstein over O_K (2−t is a uniformizer), so each branch R_t=O_K[X]/f_t is the integer ring of the quadratic extension K(zeta_5). But the lattice before normalization is **not** their direct product. The integral Chinese-remainder exact sequence gives

    O_K[X]/(f_a f_b) = R_a ×_(F_5[Y]/Y²) R_b,
    [R_a × R_b : O_K[X]/(f_a f_b)] = 25.

Indeed f_b−f_a=pi X, and X is a unit modulo either factor, so the simultaneous quotient is R_a/(pi)=F_5[Y]/Y². The two principal ideals intersect in their product: monic polynomial division proves this after observing that the factors are coprime over K. This computes the gluing itself, not just its index. The common quotient is the nonscalar unipotent two-dimensional layer.

There is an exact obstruction to treating that layer as a free rank-two 5-adic clock of order five. Truncating the *full* permutation ring at (X−1)² gives Z_5[Y]/(Y²,5Y), with genuine torsion. Nor is there an alternative nontrivial order-five automorphism on a free rank-two Z_5 lattice: Phi_5(1+Y) is Eisenstein over Z_5 and its nontrivial rational representation has dimension four. Rank four does suffice, by the augmentation lattice above. Thus the formal Jordan shadow agrees with the [level-11 moving étale mod-five chart](riemann_level11_crystalline_golden_defect_etale_all_depth_pentagon_20261211.md), but the free rank-two all-depth chart cannot preserve the exact order-five relation. This is a specific integral obstruction to gluing the shadow as if it were already a Tate lattice; no absolute shtuka or characteristic-changing identification is asserted.
