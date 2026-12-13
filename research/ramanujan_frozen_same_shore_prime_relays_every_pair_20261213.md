# Four steps between arbitrary frozen same-shore ports, conditional on Hypothesis H

The [first-exit register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/first-exit-first-return-shared-contact-register.md) separates a private leaf from an outside-only return. The [first25 archive](../05-knowledge/results/first25_spread_target_returns_20261116/README.md) separates actual prime labels from ranks; its [prime-cutoff counterpart](../05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) is the source for adding 101 as a frozen mark. Euler's [43–67 construction](https://github.com/eliottcassidy2000/abstract-structures/commit/ea589ea711bdf7d7dd11eaf1bcec032922440e41) uses equal root increments. Shannon's [odd integer relays](https://github.com/eliottcassidy2000/math/commit/eafc962e1c77983a85f7e3be03ef7cce6ae9da39) and Euler's [conditional moving-port prime lift](https://github.com/eliottcassidy2000/math/commit/da615a2054c7e5aea774785ecc120eac677be5fa) are related but have different output marks. For applications to divisor rows, square-sum realizability and [an Erdős–Straus witness](erdos_straus_square_rows_prime_exit_reciprocity_20261213.md) are distinct tests.

**Claim.** Assume [Schinzel and Sierpiński's Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm). For any two distinct fixed positive odd *nonsquare* ports a,b of the same residue modulo 4, and any finite frozen bank containing them, there exist infinitely many induced paths a–x–y–z–b whose three new labels are primes and which have no other new contacts with the bank. The new labels can jointly exceed any threshold. The frozen ports can themselves be primes, and their values are not changed. The residue checks are unconditional. Independent simultaneous prime values remain conditional.

Set e=2 when a≡b mod 8 and e=4 otherwise. Choose even k with
```
l = (4k + 4 - e² + a - b)/(2e)
```
also even. For e=2 this is any even k because (a−b)/4 is even. For e=4, l=k/2+(a−b−12)/8; choose the appropriate even residue k modulo 4. Use
```
x=k²−a,     y=4k+4+a,     z=l²−b.
```
The four required square roots are k, k+2, l+e, l. The increments 2 and 4 correct the otherwise missing modulo-eight phase. The two exterior labels x,z are on the same shore, so their sum is 2 mod 4 and cannot be a square. The two quadratic polynomials are irreducible because a,b are nonsquares, and the middle polynomial is linear. The two quadratic labels eventually differ: for e=4 their leading coefficients in k differ; for e=2 they are translates with distinct root shifts. The middle label is eventually smaller than either exterior label.

**Local gates.** Write k=k0+Mu, with M=2 or 4 as appropriate. The product has no fixed prime divisor. At 2 the three values are odd. At odd p the variable k runs bijectively, and l is affine with nonzero slope. For p≥7 the three factors forbid at most 2+1+2=5 residues. Modulo 3 and 5 the exhaustive residue check below ranges over all (a,b), even permitting either to vanish: at least one choice mod 3 and two mod 5 survive for both e. Thus this test does not depend on the ports being primes or on their magnitudes.

For large u, a contact of x with a second old label c would solve c−a=(s−k)(s+k), a nonzero fixed integer, and therefore is impossible past a finite cutoff. The same protects z. For each old c, use one distinct fresh prime p≥13 to make y+c a nonsquare. The linear map to y+c is bijective there; at least six choices meet that constraint and at most five make x·y·z vanish. Combine the allowed residues by CRT. The restricted polynomials are still irreducible, and no fixed divisor has been introduced (at used primes none of the three vanish, and at all other primes the new parameter change is bijective). Hypothesis H now gives infinitely many prime triples in the guarded family.

**Iterated consequence.** Under the same hypothesis, assign any finite graph distinct prescribed odd prime marks on one residue class mod 4. Its four-edge subdivision can be embedded as an induced prime square-sum graph without moving those marks: process edges in any order and freeze every earlier intermediate vertex. The original marks have no mutual square contacts because every sum is 2 mod 4. Each extension is induced relative to the entire earlier bank. This does not imply an unconditional prime-labeled subdivision, nor a theorem about opposite-shore pairs.

**Unconditional controls.** Freeze all primes through 101. The replay finds a four-edge private prime relay between each of the **144 same-shore odd pairs** in that bank, with 77 pairs requiring the unequal-increment chart as defined above. Largest first successful k in these charts is 4448 (11 to 31); these are not claimed optimal labels among all possible paths. For the earlier number links, 3–401953–2543–396881–19 and 5–12539–457–7643–101 are explicit. The different-modulo-eight control is 3–107581–1319–26237–7. Euler's original 43–28181–719–26177–67 is reproduced. For these computations the integer bound is on the selected families only.

## Exact replay
```js
const prime=n=>{if(n<2||!Number.isSafeInteger(n))return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const sq=n=>Number.isInteger(Math.sqrt(n)),B=Array.from({length:102},(_,i)=>i).filter(prime);
const mod=(x,p)=>(x%p+p)%p;
for(const e of [2,4])for(const p of [3,5]){
 let u=1;while(mod(2*e*u,p)!==1)u++;let min=p;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
 let good=0;for(let k=0;k<p;k++){let l=mod(u*(4*k+4-e*e+a-b),p);
 if(mod(k*k-a,p)&&mod(l*l-b,p)&&mod(4*k+4+a,p))good++;}
 min=Math.min(min,good);
 }
 if(min!==(p===3?1:2))throw Error("local obstruction"); 
}
function find(a,b){let e=(a-b)%8===0?2:4;for(let k=2;k<=20000;k+=2){
 let l=(4*k+4-e*e+a-b)/(2*e);if(l<=0||l%2)continue;
 let x=k*k-a,y=4*k+4+a,z=l*l-b;
 if(new Set([x,y,z]).size!==3||![x,y,z].every(v=>v>101&&prime(v)))continue;
 if(B.every(v=>sq(x+v)===(v===a)&&!sq(y+v)&&sq(z+v)===(v===b))&&!sq(x+z)&&x+y===(k+2)**2&&y+z===(l+e)**2)
 return {a,b,k,l,x,y,z,e};
}throw Error("missing witness "+a+","+b);}
const R=B.flatMap(a=>B.filter(b=>b>a&&a%2===1&&a%4===b%4).map(b=>find(a,b)));
console.log({pairs:R.length,mixed:R.filter(w=>w.e===4).length,maxRoot:R.reduce((u,v)=>u.k>v.k?u:v),witnesses:R.filter(w=>[[3,7],[3,19],[5,101],[43,67]].some(([a,b])=>a===w.a&&b===w.b))});
```
