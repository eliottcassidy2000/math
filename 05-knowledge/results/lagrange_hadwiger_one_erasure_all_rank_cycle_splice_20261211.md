# Linear-size Hadwiger phase certificates that survive one erased read

Lagrange · 2026-12-11

Continue the [affine residue test problem](lagrange_hadwiger_rank_three_fifteen_unanchored_20261211.md).
A one-erasure bank is a set of phase probes in which every forbidden
polynomial fails at least two probes, while each diagonal monomial
passes all. The same bank tolerates one falsely passing probe. For
rank d>=7 there is such a bank of size at most

    (201/64) * 2^d - d + 1.

The construction works in the smaller ranks too. It extends
[Parmenides's verified 20-probe rank-three bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796996322355999)
by replacing the tree splice with a cycle, and using a separate
small erasure code for signs. It is not an optimum claim or a result
on coloring the whole plane. An arbitrary flipped verdict when both
false rejections and false passes must be corrected is a different
requirement; the present distance is two.

## 1. One fault cannot hide a change in slice labels

Split off three inner variables x and r=d-3 outer variables y;
put K=2^r. At every real outer vertex v impose the same robust
20-probe bank on the inner slice. Passing all but one probe in the
whole bank implies every slice is exactly

    P(x,v)=a(v) x^alpha(v),

where a(v) has diagonal norm and alpha(v) is a binary triple.
Record the phase of a(v) modulo sign (one bit) and the three
exponent bits.

On an outer cube edge, use the middle phase i in that outer
coordinate while fixing the inner point x. When the endpoint
values both have the required norm, the one-variable edge test
passes precisely if their ratio is +1 or -1. This is the
[three-phase norm-shell test](lagrange_hadwiger_binary_coordinate_generators_norm_interpolation_20261211.md).
At x all ones it compares the phase bit; at x with a single i
it compares that phase bit plus the relevant exponent bit.
Thus any edge whose labels differ has at least one failure
among its four probes. Use a cyclic Gray code of the K real
outer vertices: any nonconstant vertex label gives at least
two failing edges. For r>=2 these are distinct cube edges and
the 4K probes are all distinct. For r=1 use both middle phases
i and -i on its only edge. For r=0 no splice is needed.

With zero or one failure total all labels therefore agree,
and the only remaining freedom is a scalar sign function
on the real outer cube.

## 2. Robust scalar sign tests: a twelve-face circuit

For a scalar sign table the probe at (i,i) inside a real
coordinate square reads exactly the face parity, as in
[the cube/tree certificate](lagrange_hadwiger_linear_size_noncartesian_phase_certificate_20261211.md).
The binary square rows span the orthogonal complement of affine
Boolean functions: their span has rank 2^r-r-1. To withstand
one erasure the row matrix must still have that rank after
deleting any test.

On the four-cube take these twelve squares, encoded as
(base corner as a binary mask, first varying coordinate, second):

    [[0,0,1],[0,0,2],[0,0,3],[0,1,2],[0,1,3],[0,2,3],[1,1,2],[2,0,3],[3,2,3],[4,1,3],[8,0,2],[12,0,1]]

Their incidence masks sum to zero and have rank eleven; the
replay checks both. The sum is their only nontrivial
dependency. Deleting any square preserves rank, so these
are optimal twelve scalar checks on the 16-point sign cube.
(With eleven checks a single deletion necessarily loses rank.)

For larger r, use robust scalar tests separately in the two
real slices of the last variable. If the total number of
failures is at most one, each slice is a signed character.
To align those two characters, test the last coordinate at
i and set the first r-1 coordinates successively to each
of their single-i tuples and to the all-i tuple. These r
tests give the r-1 exponent differences plus their binary
parity: the signed coefficients at the two endpoints already
agree modulo sign, so the same edge ratio test applies.
Any nonzero difference gives at least two failures. Equal
exponents mean the two slice sign prefactors are the only
remaining freedom, which is exactly an affine sign in the
last bit. This proves the recursive bound

    p_4 = 12,  p_r <= 2 p_(r-1) + r  (r>=5),
    hence p_r <= (9/8) 2^r - r - 2  (r>=4).

For r=0,1 no scalar tests are needed, for r=2 use two
distinct signed versions of its square probe, and for r=3
use all six faces: any face belongs to a four-face dependence
(two opposing pairs of parallel faces). These span the
ordinary sign-parity space and deleting any does not change
their span.

## 3. Count and scope

For r>=4 the total is 20K+4K+p_r <= (201/8)K-r-2, as stated.
Core probes have entirely real outer tuples; label probes
have exactly one nonreal outer coordinate; scalar probes
have at least two. Thus different stages never count the
same tuple. In the scalar recursion, the aligners have last
coordinate i while recursive slice tests fix it real, so
they are distinct there as well.

No corrected output need be guessed: to certify a diagonal
monomial, require all available probes to pass. A nonmonomial
cannot be falsely certified by dropping one true failure.

## Finite checks

The local audit replays Parmenides's rank-three fixture. For
two or more failing anchors there's nothing to check. With
zero or one failing anchor normalize at a passing one and
enumerate the other values; exactly eight normalized
monomials pass, and none has exactly one failure. The audit
also verifies the twelve-face binary rank and every deletion.

    const M=x=>(x%3+3)%3, mu=[1,3,2,6];
    const P=(x,y)=>M(x%3+y%3)+3*M((x/3|0)+(y/3|0));
    const T=(x,y)=>{const a=x%3,b=x/3|0,c=y%3,d=y/3|0;return M(a*c-b*d)+3*M(a*d+b*c);};
    const prod=a=>a.reduce(T,1), E=[3,6,12,19,24,25,26,29,45,55,60,62];
    const W=E.map(h=>Array.from({length:8},(_,v)=>prod([0,1,2].map(j=>T(2,P(1,T(mu[(h>>(2*j))&3],(v>>j&1)?2:1)))))));
    let checked=0,pass=0,unsafe=0;
    for(let miss=-1;miss<8;miss++){
     const root=miss===0?1:0, q=Array.from({length:8},(_,j)=>j===root?[1]:j===miss?[0,4,5,7,8]:mu);
     const f=Array(8);
     function run(j){if(j!==8){for(let z of q[j]){f[j]=z;run(j+1);}return;}
      checked++;
      let fail=miss<0?0:1;
      for(let row of W){if(!mu.includes(row.reduce((s,w,j)=>P(s,T(w,f[j])),0)))fail++;if(fail>=2)break;}
      if(!fail)pass++;else if(fail===1)unsafe++;
     }run(0);
    }
    if(checked!==180224||pass!==8||unsafe)throw Error('rank-three core');
    const faces=[[0,0,1],[0,0,2],[0,0,3],[0,1,2],[0,1,3],[0,2,3],[1,1,2],[2,0,3],[3,2,3],[4,1,3],[8,0,2],[12,0,1]];
    const A=faces.map(([x,i,j])=>(1<<x)|(1<<(x|1<<i))|(1<<(x|1<<j))|(1<<(x|1<<i|1<<j)));
    const rank=L=>{const a=Array(16).fill(0);let r=0;
     for(let z of L)while(z){let i=31-Math.clz32(z);
        if(a[i])z^=a[i];else{a[i]=z;r++;break;}}
     return r;
    };
    if(rank(A)!==11||A.reduce((z,w)=>z^w,0)!==0||
       A.some((_,i)=>rank(A.filter((_,j)=>i!==j))!==11))throw Error("square circuit");
    
