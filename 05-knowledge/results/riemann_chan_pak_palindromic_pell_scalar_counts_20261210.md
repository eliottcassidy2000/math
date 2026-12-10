# A palindromic Chan–Pak closure is a primitive Pell norm

The [boundary-matched reversal law](chan_pak_scalar_readout_reversal_dual_20261210.md) makes short scalar readouts collide. Folding the free word and its reverse together instead turns the same boundary into an arithmetic decoder. The scalar becomes a primitive norm in Z[√2]. It has at most 2^(ω(N)−1) positive coded states per normalized scalar N, and no varying odd prime divisor from the inert classes 3 and 5 mod 8. Thus a separator is not needed for a subexponential multiplicity bound.

The resulting explicit family gives at least **0.2757315… bits per vertex** at each sufficiently large exact order and in any prescribed odd residue class modulo 2^e, for each fixed e. This does not improve the best packed entropy rate. It supplies a different closure algorithm with a fixed terminal tail, a precise list decoder, and an odd-prime obstruction. It is not an exact realization theorem for all odd Hamilton counts.

## Fold the word, not the data

Use the same transitive letters L_s=[[1,2],[2^(s+1),2^(s+1)]], s≥1, at vertex cost s+2. Let the seed state be x=g x_0 with primitive x_0=(D_0,U_0) and odd g. Suppose the suffix T satisfies

    (1,1)L_T = x_0^T J,      J=[[1,2],[2,2]].

The tables below use only such literal seeds and suffixes, with every root reaching its entire seed. Starting from x, execute w, then rev(w), then this same fixed T, and finish with the standard strong singleton. No sink chain is appended. Since J L_rev(w)=L_w^T J, the true scalar is

    H_w = g N(D,U),    (D,U)=L_w x_0,
    N(D,U)=D²+4DU+2U²=(D+2U)²−2U².

The total vertex cost is n_0+2 cost(w)+cost(T)+1. The J-symmetry giving paired reversal collisions in a short one-sided readout now gives a norm rather than a linear form.

## What the prime factors remember

Every normalized state stays primitive: L_s has determinant a signed power of 2, so a newly shared prime could only be 2, while D stays odd. For α=D+(2+√2)U the two factors α and its conjugate have no common odd prime ideal, since their difference is 2√2 U. Consequently an inert odd p cannot divide N at all. Equivalently every varying odd prime is 1 or 7 mod 8; p in classes 3 or 5 mod 8 can occur in H_w only from the fixed seed multiplier g. Elementary proof of the obstruction: if p is inert and divides N then (D+2U)²≡2U² mod p forces p|U and then p|D. This is a local obstruction to prescribing arbitrary odd-prime divisibility inside a **fixed** folded seed family, not a global restriction on strong tournament counts.

For the positive norm multiplicity, Z[√2] is norm-Euclidean (round both coordinates, getting a remainder with absolute norm <1). Its units are generated up to sign by ε=1+√2, so positive units of norm +1 are ε^(2j); see the elementary [quadratic-unit discussion](https://kconrad.math.uconn.edu/blurbs/ringtheory/euclideanrk.pdf). For each split prime power in N, all its exponent must go into one of two conjugate factors, by primitivity. There are at most 2^ω(N) choices, and at most one representative per unit class in the required cone:

    1 < α/√N < √[(2+√2)/(2−√2)] = ε.

Indeed the cone is narrower than a positive norm unit step. Within each pair of conjugate assignments, at most one can land in this cone: conjugation sends a valid ratio r to 1/r∈(1/ε,1), and the next positive norm unit sends it into (ε,ε²). This proves the 2^(ω(N)−1) bound for these positive states (N>1). A list decoder can factor N, try the conjugate assignments, normalize into this cone by the Pell unit, and strip the projective letters. It need not guess a sink length or test an entire scalar range.

This bound is subexponential in vertex cost without any analytic estimate on split primes: the product of ω distinct primes is at least (ω+1)!, whereas D+U grows by at most 2^(s+2) per letter. Thus log H_w=O(n) and ω(N)=O(n/log n). In an exact check with both normalized seeds (1,2),(1,4) all 18,560 words of cost 30 had distinct norms for each seed. For (1,4) all 395,033 words of cost 38 were likewise distinct. This is a check, not a claim of exact injectivity at all lengths.

## All exact-order parities and odd dyadic residues

Use the following literal seed bank. Outgoing masks use vertices 0,…,n_0−1 and root 0. The first two columns give the final order parity and the fixed scalar class modulo 16 after a nonempty word. D,U below are actual seed counts; normalize by their gcd.

| parity | class mod 16 | root-0 outgoing masks | (D,U) | tail T |
|---:|---:|---|---|---|
| 0 | 1 | 6,0,2 | (1,4) | 2 |
| 0 | 3 | 22,0,2,7,14 | (3,12) | 2 |
| 0 | 5 | 34,0,155,243,3,150,183,19 | (29,58) | 1 |
| 0 | 7 | 36,21,0,7,13,30 | (15,30) | 1 |
| 0 | 9 | 2,0 | (1,2) | 1 |
| 0 | 11 | 10,0,3,6 | (3,6) | 1 |
| 0 | 13 | 62,36,16,6,10,28 | (13,104) | 3 |
| 0 | 15 | 62,48,34,6,12,24 | (15,120) | 3 |
| 1 | 1 | 18,0,99,87,102,11,35 | (33,68) | 1,4 |
| 1 | 3 | 14,8,2,4 | (3,12) | 2 |
| 1 | 5 | 26,16,3,6,12 | (13,26) | 1 |
| 1 | 7 | 78,112,10,34,109,5,44 | (95,190) | 1 |
| 1 | 9 | 46,8,2,4,15,30 | (9,36) | 2 |
| 1 | 11 | 116,89,122,17,64,26,40 | (67,134) | 1 |
| 1 | 13 | 18,0,3,7,14 | (5,10) | 1 |
| 1 | 15 | 10,92,89,0,9,31,57 | (23,46) | 1 |

Proof of the residue claim and higher lifts: after the first letter, U is divisible by 4 and D≡D_0+2U_0 mod 8. Later letters preserve this D residue. Fix e, increasing to at least 4 if needed. A short calibration after an arbitrary nonempty free word first uses a sufficiently long letter to make U divisible by 2^e. It preserves the required D class modulo 8. For each j from 3 to e−1, a pair of letters with first length j−2 and second sufficiently long changes D by 2^j times an odd number modulo 2^e (because the first new U is 2^(j−1)(D+U)); it restores U≡0 mod 2^e. If bit j already agrees, use two long letters instead. The latter pair leaves D unchanged modulo 2^e. Process the bits in increasing order. A final sufficiently long letter fills a fixed total calibration cost independent of the input word, by allowing its length to absorb the bounded cost difference. Both the total cost and **number of calibration letters** are fixed. All calibration is inside w and is mirrored automatically.

Once U≡0 mod 2^e, N≡D² mod 2^e. Squaring sends the coset D≡b mod 8 onto the coset N≡b² mod16 at any higher precision: for D=b+8t the correction to b² divided by 16 is bt+4t², a permutation modulo each power of 2 by its odd linear derivative. Each of the 16 order-parity/residue pairs has a row above, and each g is odd. This gives every prescribed odd target modulo 2^e without restricting the free letters or changing the chosen exact order.

The projective strip decoder recovers every positive letter because the ratio D/U lies in a disjoint interval determined by the last s. The full positive word is injective on a common seed (if one word ended early, a further positive prefix cannot return to the seed since D increases). Strip the fixed number of calibration letters to recover the original free word. Words of exact cost b are ordered compositions with parts ≥3, with generating function reciprocal to 1−z³/(1−z); the growth base is 1/ρ where ρ+ρ³=1. Taking b=(n−O_e(1))/2 and dividing by subexponential norm multiplicity gives the stated rate −(1/2)log₂ρ. The return path costs vertices, which is why this is not an improvement over packed closure. The new feature is arithmetic control of *all* scalar collisions in this reciprocal subfamily, not a claim that every one-sided readout is injective.

## Literal replay

The rows above are checked by path enumeration, including the two ordered bins of the U count and the allowed empty first bin. The same code independently validates the exact boundary row and reachability. The initial small even seed is a path of length one; for large prescribed order the free word and strong finish are nonempty as required.

```js
const seeds = [[0,1,[6,0,2],1,4,[2]],[0,3,[22,0,2,7,14],3,12,[2]],[0,5,[34,0,155,243,3,150,183,19],29,58,[1]],[0,7,[36,21,0,7,13,30],15,30,[1]],[0,9,[2,0],1,2,[1]],[0,11,[10,0,3,6],3,6,[1]],[0,13,[62,36,16,6,10,28],13,104,[3]],[0,15,[62,48,34,6,12,24],15,120,[3]],[1,1,[18,0,99,87,102,11,35],33,68,[1,4]],[1,3,[14,8,2,4],3,12,[2]],[1,5,[26,16,3,6,12],13,26,[1]],[1,7,[78,112,10,34,109,5,44],95,190,[1]],[1,9,[46,8,2,4,15,30],9,36,[2]],[1,11,[116,89,122,17,64,26,40],67,134,[1]],[1,13,[18,0,3,7,14],5,10,[1]],[1,15,[10,92,89,0,9,31,57],23,46,[1]]];
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(w=>[v,...w])):[[]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [par,res,out,d0,u0,T] of seeds){
 const n=out.length,V=out.map((_,i)=>i);
 for(let i=0;i<n;i++){if(out[i]>>i&1)throw Error("diagonal");for(let j=i+1;j<n;j++)if(((out[i]>>j&1)+(out[j]>>i&1))!==1)throw Error("tournament");}
 let seen=1;for(let c=0;c<n;c++)for(const i of V)if(seen>>i&1)seen|=out[i];
 if(seen!==(1<<n)-1)throw Error("root");
 const path=w=>w.every((j,k)=>!k||(out[w[k-1]]>>j&1));let d=0,u=0;
 for(const w of perm(V)){if(path(w))d++;const i=w.indexOf(0);if(path(w.slice(0,i))&&path(w.slice(i)))u++;}
 if(d!==d0||u!==u0)throw Error("state");
 const g=gcd(d,u),D=d/g,U=u/g;let a=1,b=1;
 for(const s of [...T].reverse()){const c=2**(s+1);[a,b]=[a+c*b,2*a+c*b];}
 if(a!==D+2*U||b!==2*D+2*U||g*(D+2*U)**2%16!==res||(n+1+T.reduce((z,s)=>z+s+2,0))%2!==par)throw Error("closure");
}
console.log(seeds.length);
```

The [five-cube geometry and signed triples](https://github.com/eliottcassidy2000/math/commit/5a568890) and the [marked graphic prime-bank tests](riemann_pollock_graphic_hall_moore_tiling_transition_20261210.md) use separate mechanisms. Here the square is the literal discriminant-8 norm behind the boundary form: it identifies which local divisibility can be varied and which is frozen. The next sharper question is whether this cone and the word constraints actually force norm injectivity, beyond the subexponential list bound.
