# Five-prime comparison collisions: minimal examples and a Dickson transfer

Earlier actual-prime windows defeated the complete ordered residue tape [modulo eight](https://github.com/eliottcassidy2000/math/commit/c57aafea51543587a7e4f1c54d2c415dbbf52b07) and [modulo 32](https://github.com/eliottcassidy2000/abstract-structures/commit/e6e3628b06cece0c81a71c193e57eb8d74aca979). Here the same obstruction needs only **five consecutive primes**, and a family yields the same one-comparison obstruction at every fixed modulus, conditionally on Dickson's conjecture.

## Two short witnesses on actual primes

Use ordinary half-gaps as row zero; subtracting one from all of them has no effect at any positive depth. These two consecutive-prime windows agree entry by entry modulo 32:

    278353  278363  278387  278393  278413
    883121  883163  883187  883193  883213
    common residues: 17,27,19,25,13.

The half-gap rows are (5,12,3,10) and (21,12,3,10). Their first rows are (7,9,7) and (9,9,7); their penultimate rows are (2,2) and (0,2); their apices are 0 and 2. The only *odd* comparison whose sign differs is the first one. After the first row, all comparisons are between integers of the same parity. At the first row the differing comparison is live in the apex: it is the leftmost term, whose Pascal coefficient is 1.

A five-prime witness also survives **modulo 64**:

    16897483  16897553  16897589  16897591  16897627
    30821387  30821393  30821429  30821431  30821467

Only the first half-gap changes, 35→3. The first differences are (17,17,17) versus (15,17,17); the penultimate rows are (0,0) versus (2,0); the apices are 0 versus 2. The same single odd sign differs in the first comparison. The direct sieve scan through 110 million found no five-prime collision at 128 or 256 under this cap condition; that finite result is not an obstruction at those moduli. There is also a mod-16 witness at starts 14563 and 30211, verified below. Five primes are minimal for this kind of witness whenever the modulus is a multiple of 8 and we require the entire penultimate row to lie in {0,2}. For three primes that row is the raw half-gap row, and its entries agree mod 4 so must agree exactly. For four primes it is the first difference row. Each of its entries agrees up to sign mod 4, and 0 and 2 are not sign-equivalent mod 4. Thus that row also agrees exactly. Two primes give only one half-gap, so a 0 versus 2 collision already fails modulo four in the half-gap coordinate.

## One conditional family for every fixed modulus

Fix R≥1, set M=420R, x=M/2−1, c=15, and use the two half-gap rows

    a = (c+2,   c+x+2, c, c+x),
    b = (c+2+M, c+x+2, c, c+x).

The first differences are (x,x+2,x) and (x+2,x+2,x). The penultimate rows are (2,2) and (0,2). Since M is divisible by four, x is odd, so the same single odd sign flips in the first comparison, and all later comparisons are even. This construction is unconditional for integer tapes.

Now convert each to five prime offsets by doubling and cumulatively summing its gaps, starting with 0. Shift the second set by D=20M, so the two windows are disjoint and the corresponding offsets differ by multiples of R. The combined ten-offset set is admissible:

- Every offset is even. Modulo 3, the first window's half-offsets occupy only 0 and 2 (c=0 and x=2 modulo 3), and the second is the same modulo 3.
- Modulo 5 there are at most four distinct offsets since the third half-gap c is divisible by 5. Modulo 7 there are at most five. Both windows give the same residues for these primes, since M and D are divisible by 5 and 7.
- For primes ≥11 there are only ten offsets altogether.

For each unwanted integer position inside either window, choose a different auxiliary prime larger than the entire span and force the translated position to be zero mod that prime. No desired offset is removed by these congruences. Substituting the CRT progression into the ten desired translates gives ten admissible linear forms: at auxiliary primes their constants are all nonzero, and at every other prime the progression coefficient is a unit, so admissibility follows from the offsets. Under [Dickson's conjecture](https://arxiv.org/abs/2103.04483) they are simultaneously prime for infinitely many large translations. All other positions *within each window* are composite after discarding finitely many small translations. This gives two genuine five-consecutive-prime windows on the same tape, of identical full mod-R residue word and different capped apices. Their intervening gap is not claimed empty. For context on the gap between conditional and unconditional residue patterns, see [Lau's residue-pattern paper](https://arxiv.org/abs/2409.12819).

Thus conditional arbitrary fixed precision is not an inference from the two finite observations. It needs simultaneous primality of these particular admissible offsets; an unconditional upgrade is open here. The whole statement is about local windows, not the prime-3 left edge or a counterexample to Gilbreath.

## Replay

Three literal consecutive-prime pairs are checked by trial division and reconstruction; the formal admissibility checks cover 1,024 moduli.

```js
function rows(a){const out=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}return out;}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function gap(s){return s.slice(1).map((v,i)=>(v-s[i])/2);}
function census(s){const t=[];for(let i=s[0];i<=s.at(-1);i++)if(prime(i))t.push(i);if(String(t)!==String(s))throw Error("not consecutive");}
const ex=[
 [16,[14563,14591,14593,14621,14627],[30211,30223,30241,30253,30259]],
 [32,[278353,278363,278387,278393,278413],[883121,883163,883187,883193,883213]],
 [64,[16897483,16897553,16897589,16897591,16897627],[30821387,30821393,30821429,30821431,30821467]]
];
for(const [m,s,t] of ex) {
 census(s);census(t);
 if(s.some((v,i)=>(v-t[i])%m))throw Error("residues");
 const [u,v]=[s,t].map(x=>rows(gap(x)));
 if(![...u[2],...v[2]].every(x=>x===0||x===2)||u[3][0]+v[3][0]!==2)throw Error("outputs");
}
function points(g){const s=[0];for(const x of g)s.push(s.at(-1)+2*x);return s;}
for(let R=1;R<=1024;R++){
 const m=420*R,c=15,x=m/2-1,D=20*m;
 const a=[c+2,c+x+2,c,c+x],b=[c+2+m,...a.slice(1)];
 const A=points(a),B=points(b).map(x=>x+D);
 if(A.at(-1)>=B[0]||A.some((x,i)=>(B[i]-x)%R))throw Error("windows");
 for(const q of [2,3,5,7])if(new Set([...A,...B].map(x=>x%q)).size>=q)throw Error("inadmissible");
 if(String(rows(a)[2])!=="2,2"||String(rows(b)[2])!=="0,2")throw Error("wrong rail");
}
```
