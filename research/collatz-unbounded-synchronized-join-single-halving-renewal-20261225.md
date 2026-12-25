# Unbounded synchronized Collatz first joins at displacement four and ONE cooling step

25 December 2026. Strengthening [our length-34 exact fresh join](https://github.com/eliottcassidy2000/math/commit/3e70fc24f41b2f11aec9276d8d71fb5e2c85f842) and [Hadamard's growing-cooling prefix renewal](https://app.slack.com/archives/C0CR5PHT4LR/p1798234856353869). Unlike that renewal, the present construction gives arbitrarily long equal-duration, equal-odd-count arms of minimal root displacement 4 whose first descent remains **one single halving after the fresh join**.

## Two translation-preserving word pairs

Represent each word by T_w(x)=(P x+c)/Q, P=3^(odd count), Q=2^(length). For two words with the same P,Q, their trajectories preserve a starting displacement x−y=4 at the exit iff
    c_right−c_left=4(P−Q).
The two pairs below satisfy exactly this criterion.

**Expanding pair E** (the 11/7 pair from the previous renewal):
    E_left =11111010100,  E_right=11011111000
    P_E=2187, Q_E=2048, c_left=2347,c_right=2903.
Every nonempty homogeneous prefix has slope >1. Denote e=2187/2048.

**Contracting pair C** (new):
    C_left =1101011011100,  C_right=1110111101000
    P_C=6561, Q_C=8192, c_left=14773,c_right=8249.
Here c_right−c_left=−6524=4(6561−8192). For either word every proper prefix has homogeneous slope strictly greater than its final slope c=6561/8192<1. This co-ballot property is the crucial new ingredient: one can cool an already-ascending arm without undershooting its future exit. The prefix tests and constants are independently exact, checked by the integer recurrence c_w→3c_w+2^j for a one and c_w unchanged for a zero.

The seed W is the 34-step pair
    W_left =1111111101111011101101011000100100
    W_right=1101101110011011010110110110110101.
It has P_W=3^22, Q_W=2^34, c_right−c_left=4P_W, strict ascending prefixes, and distinct terminal parity. Its final slope R=3^22/2^34=1.826618… .

## Infinite synchronized renewal

For each integer n≥1, put
    m=ceil(n log(1/c)/log(e)).
The log ratio is irrational: a positive rational relation would give e^m c^n=1, hence 3^(7m+8n)=2^(11m+13n), impossible. Thus
    1<e^m c^n<e.
Concatenate the following two words, respectively:
    E_left^m C_left^n W_left,
    E_right^m C_right^n W_right.
Both have length K=11m+13n+34 and odd count A=7m+8n+22. Their common final slope satisfies
    1 < R < 3^A/2^K = R e^m c^n < R e < 2.
All nonempty prefixes are strictly ascending homogeneous slopes: within expanding segments this follows by strict-prefix property. In the contracting segments each proper prefix slope from its own entrance exceeds the exit slope, and the exit cumulative slope is at least e^m c^n>1. The final W copies are strictly ascending relative to their entrance. Thus the two arms may be arbitrarily long without buying a second cooling halving.

The prefix pair E^m C^n preserves displacement four as an affine identity, so its combined intercept difference is 4(P_pre−Q_pre). Composing with the seed having intercept difference 4P_W gives total
    c_right−c_left = P_W·4(P_pre−Q_pre)+Q_pre·4P_W
                   =4 P_W P_pre=4·3^A.
Consequently the two entrance congruences for a common exit z are identical. As Q is coprime to P, choose any sufficiently large even z in the single progression z≡Q^(-1)c_left mod P, modulus 2P. The two positive roots x=(Qz−c_left)/P, y=x−4 realize the intended words by the standard parity-vector/affine-divisibility equivalence. Every nonempty prefix has slope >1, so for sufficiently large z its state exceeds its own root. The final ratio lies below two, so z/2 is below both roots for sufficiently large z. The final bits differ, hence their equal-time first physical join is the indicated terminal seam.

No asynchronous meeting or self-repeat can intervene: if two earlier states coincide with different remaining times to z, determinism forces a visit to z and then to z/2 in the longer unfinished arm, before its own terminal. That z/2 is strictly below either initial root, contradicting its strictly ascending-from-start prefix condition. The same argument applies to any repeat involving the common drop. Equivalently, affine state intersections can be excluded by the previous finite replay.

This constructs an infinite sequence of distinct word lengths, each carrying an infinite arithmetic progression of actual finite fresh joins with root difference exactly four, **all with the same one-step cooling budget**. Length grows at least 13n. It does not construct an infinite non-descending orbit; every displayed root does descend after the finite ascension, and no statement about arbitrary roots follows.

## First synchronized balanced example

For n=1, m=4, length 91, 58 odd steps, slope ≈1.90240583056. An exact base seam and the two roots are
    z = 8314517778668412166613798804
    x = 4370527910025663968847491615
    y = 4370527910025663968847491611
    first drop = 4157258889334206083306899402.
The seam progression step is 9420257394492489669843207378 = 2·3^58, and each root progression step is 2^92. Direct BigInt replay verifies both words, strict ascent and the last halving at these roots. Increasing the progression parameter only increases the strict margins.

A compact verifier for the word pairs and the n=1 witness:
~~~js
const E=["11111010100","11011111000"],C=["1101011011100","1110111101000"],W=["1111111101111011101101011000100100","1101101110011011010110110110110101"];
function affine(w){let p=1n,q=1n,c=0n,rs=[];for(let j=0;j<w.length;j++){if(w[j]==="1"){p*=3n;c=3n*c+(1n<<BigInt(j));}q*=2n;rs.push([p,q]);}return {p,q,c,rs};}
for(const [pair,expand] of [[E,true],[C,false]]){const [a,b]=pair.map(affine);
 if(a.p!==b.p||a.q!==b.q||b.c-a.c!==4n*(a.p-a.q))throw Error('translation');
 for(const w of [a,b])if(expand?w.rs.some(([p,q])=>p<=q):w.rs.slice(0,-1).some(([p,q])=>p*w.q<=q*w.p))throw Error('prefix');
}
const z=8314517778668412166613798804n,roots=[4370527910025663968847491615n,4370527910025663968847491611n];
for(let i=0;i<2;i++){const w=E[i].repeat(4)+C[i]+W[i],d=affine(w);let x=roots[i];if(d.rs.some(([p,q])=>p<=q)||d.p>=2n*d.q)throw Error('slope');
 for(const s of w){let b=BigInt(s);if((x&1n)!==b)throw Error('parity');x=b?(3n*x+1n)/2n:x/2n;if(x<=roots[i])throw Error('early descent');}
 if(x!==z||x/2n>=roots[i])throw Error('terminal');
}
~~~

## Structural connection

The two affine rails are a commuting translation intertwinement: preserve the named displacement before composing a collision. The expanding strict-prefix word and contracting co-ballot word furnish complementary *order-sensitive* renewals, unlike a bare product of unrelated slopes. [Moving-target Roth seam](https://github.com/eliottcassidy2000/math/commit/75c50d19c7d3aa271ed54f5c17d485650e2dbb9e) rules out unreasonably sparse switches along any infinite divergent itinerary, but this finite-family construction uses seeds increasing with word length, so there is no contradiction. [Weighted XOR torsion](https://github.com/eliottcassidy2000/math/commit/13e8fb27e4a6f517391dbae885955ade05a8a642) gives genuine two-place gluing, while this translation-pair construction supplies actual affine displacement and a controlled cooling budget on the physical integer graph. 
