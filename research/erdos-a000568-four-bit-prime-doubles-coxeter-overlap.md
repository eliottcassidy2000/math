# Four binary digits of A000568 read prime doubles without counting tournaments

Let A(n)=[A000568(n)](https://oeis.org/A000568/internal). For every prime p≥7, the four bits of A(2p)/2^p modulo 16 read p modulo 32 with no tournament computation:
```
p=4j+1:  A(2p)/2^p ≡  6j    mod 16
p=4j+3:  A(2p)/2^p ≡ 13−2j  mod 16.
```
These two progressions permute the eight even and eight odd residues independently. This is an exact low-digit law, not a way to read the entire exponentially large integer from a fixed-size statistic. It extends the archived [2-adic tournament calculation](https://github.com/eliottcassidy2000/math/commit/e31ea7020fbe90f7a741fb0024e5bf3922f19552) and keeps the cycle structure used in the [prime modular-tree census](https://github.com/eliottcassidy2000/math/commit/62430ddb33e685494ae50f00d05e24c837bb3e02).

## Dynkin/Coxeter overlap is the actual symmetry counter

For an odd cycle of length a, take its permutation representation over C, split as the trivial line plus the Coxeter representation of A_(a−1) (the sum-zero vectors). Between two cycles the space of intertwiners has dimension gcd(a,b), since they share that many roots of unity as eigenvalues; equivalently there are gcd(a,b) orbits on cross-pairs. The shared trivial line always gives one direction; any higher overlap is genuinely between the two Coxeter representations. This makes the [Dynkin archive](https://github.com/eliottcassidy2000/math/commit/0bc10c71d65234987c66d30988d7b78f00baf506) a representation-theoretic dictionary here, not a match between diagram numbers. Inside an odd cycle each cyclic separation up to sign gives one binary direction, namely (a−1)/2 in total. An even cycle instead swaps the two ends of an antipodal edge under a power and cannot fix a tournament.

For an odd partition λ=(a₁,…,a_k) of n, Burnside's sum is therefore 2^E/z_λ with E=(n−k)/2+Σ_(i<j) gcd(a_i,a_j), and z_λ=∏ a_i·∏ m_a!. The latter factorials account for identical cycles. Consequently for even n≥12, write
```
S(N) = Σ 1/(ab)  over positive odd coprime a<b, a+b=N.
```
All denominators in S are odd. The complete four-bit law is
```
A(n)/2^(n/2) ≡ S(n) + 1[3|n]·(4/9)S(n/3) + 8 S(n−2)    mod 16.
```

**Why only these shelves survive.** With k≥6 even the excess exponent after extracting n/2 is at least k(k−2)/2−ν₂(k!)≥4, even before counting any nontrivial overlap. With k=2, unequal cycles contribute only for gcd 1 or 3. Equal odd lengths at n≥12 have excess n/2−2≥4 and vanish. With k=4, the base excess is four. Four equal cycles have a nontrivial pair overlap and vanish at these sizes; two equal pairs also vanish, since at least one repeated length is ≥3, supplying at least two extra powers against the two saved factorial bits. Distinct cycles have no factorial saving. The only survivors have a pair or triple of ones and all other pairs coprime: the types 1,1,a,b or 1,1,1,b. Their weights mod 16 are eight times the coprime odd-pair weights at size n−2 (the triple-one case has an extra denominator 3, inconsequential modulo two). This proves the stated residue and the integrality of the normalization. It also gives the parity test φ(n)/2 mod 2, because each summand in S is odd. For odd n≥5 the same bound on cycle numbers immediately gives A(n)/2^((n−1)/2) ≡ n+2 mod 4: use the one-cycle term 1/n and the only surviving three-cycle type 1,1,n−2 at this precision.

**The prime-double shortcut.** At n=2p with p≥7 the gcd-three term vanishes and φ(2p−2)/2 is even (2p−2 is a multiple of four strictly greater than four). Thus only S(2p) remains. Every odd a<p is admissible. The inverse of a(2p−a) mod 16 depends only on a mod 4. The two values, for a=1 and a=3, add to 6 mod 16 for every odd p: for p=1,3,5,7 mod 8 the inverse pairs are (1,5), (13,9), (9,13), (5,1). If p=4j+1 there are j full pairs. If p=4j+3 there are j full pairs and the extra inverse of 2p−1, equal to 13+8j mod 16. This gives the two formulas.

## A level-11 companion that reads a different residue

For the [level-11 newform 11.2.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/), take its associated [elliptic curve with rational 5-torsion](https://www.lmfdb.org/EllipticCurve/Q/11/a/2). For p≠5,11 this torsion injects on reduction, so the Hecke coefficient a_p is p+1 mod 5. Joining this reading with the tournament four-bit read therefore recovers p mod 160 for p≥7, p≠11, by CRT. But the coefficient alone cannot replace the tournament packet: a_7=a_17=−2, while the normalized tournament residues at sizes 14 and 34 are 11 and 8. The comparison says which data each mechanism keeps; it does not make A000568 the coefficients of the newform. [Reusable Coxeter-overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/fadb9ec06baa58f6c935f0e589a2b6a4566c06d1/concepts/tournament-symmetry/coxeter-overlap-reads-tournament-digits.md).

## Exact check of the two formulas

The full odd-partition check below need not compute any large tournament number; it compares only residues. It matches at every even size 12 through 60.
```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=x=>{for(let j=1;j<16;j+=2)if((x*j)%16===1)return j;throw Error("not odd")};
function pair(n){let z=0;for(let a=1;2*a<n;a+=2)if(gcd(a,n)===1)z+=inv(a*(n-a)%16);return z%16}
function pred(n){return (pair(n)+(n%3===0?4*inv(9)*pair(n/3):0)+8*pair(n-2))%16}
function burn(n){let res=0,L=[];
 function visit(left,min){
   if(!left){let E=0,D=1,w=0;for(let i=0;i<L.length;i++){
    let a=L[i];E+=(a-1)/2;for(let j=0;j<i;j++)E+=gcd(a,L[j]);
    D=D*(a%16)%16;let t=1;for(let j=i-1;j>=0&&L[j]===a;j--)t++;
    while(t%2===0){w++;t/=2}D=D*(t%16)%16;
   }let k=E-w-n/2;if(k<0)throw Error("negative");if(k<4)res=(res+2**k*inv(D))%16;return;}
 for(let i=min;i<=left;i+=2){L.push(i);visit(left-i,i);L.pop()}
 }
 visit(n,1);return res
}

for(let n=12;n<=60;n+=2)if(burn(n)!==pred(n))throw Error(n);
```
