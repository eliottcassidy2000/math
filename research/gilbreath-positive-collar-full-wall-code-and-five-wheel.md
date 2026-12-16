# The complete positive reset-collar wall code, and the mod-five cutoff

This extends [the two-mark arbitrarily long dyadic clocks](https://github.com/eliottcassidy2000/math/blob/23b24e8c18944635bfb833a35fa68c8f959c11a6/research/gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md) from period existence to exact programming of the whole wall, and complements [the one-pulse pricing formula](https://github.com/eliottcassidy2000/math/blob/9757a99a5b82662a5ceb57150604a86abe42f33a/research/gilbreath-positive-collar-exact-pulse-price.md). The [atlas carry/Rule-90 separation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md) suggests keeping the Pascal source, its integer seam, and the wall observation separately.

Take physical even top entries g(0)=4 and g(j+1)=A+6e_j for j≥0, with A=2 or 6, e_0=0, and e_j binary. Start the odd wall at any of 1,3,5,7. Let c_a encode wall 1+2c_a at depth a+1 for a≥1, with c_0=0 a formal mark. Exactly the following holds:

1. The set of infinite post-reset wall traces is the binary language c_0=c_1=0 with no adjacent ones. Every such trace is produced constructively. A free input bit survives precisely at each c_a=1, when the next output is forced back to zero. Any N wall values after the known reset have F_(N+2) possible traces.
2. Every such marked trace of period P=2^k can be compiled with e_j=0 for j≥P−1, i.e. the top is constant A from index P. This cutoff is sharp for P≥4 among tapes eventually equal to A: the trace with its only one at a=P−1 in each period forces e_(P−2)=1. The number of P-coded choices satisfying that support cutoff is 2^(number of ones per period minus c_(P−1)). Conversely an eventually constant top in this alphabet yields a dyadic-periodic post-reset trace; exact odd periods greater than one require an infinite nonconstant tail.
3. A=6 avoids the mod-three objection, since after the initial 4 all gaps are 6 or 12. Yet requiring all visited integers to avoid 0 mod 5 caps the first reheat at depth 5, exactly. This cap is for this alphabet and seam, not arbitrary cap-12 tapes or the actual prime wall.

## Exact causal inverse

The first two wall drivers are 4 and 2, so all four odd histories coalesce at 1 at depth 2; one tap cannot merge four states. Let D=I+S act on binary sequences, with S shifting to the next index. The row-1 driver is 2. On its right the even strip at row d≥1 is 6 times D^d e, because absolute difference on {0,6} is XOR after scaling (the first difference also removes A). The leftmost even driver at row a+1 is therefore 2+2b_a, starting b_0=0. A sibling 0 leaves its phase alone, while 6 swaps 2 and 4. Hence b_(a+1)=b_a XOR (D^(a+1)e)_0. Summing in the binary field and using e_0=0 gives

    b_a = XOR over 1≤j≤a of binom(a+1,j+1)e_j.

The seam at the odd wall acts differently: driver 2 resets either odd state to 1, whereas driver 4 swaps 1 and 3. Thus c_(a+1)=b_a(1−c_a). If c_a=0, set b_a=c_(a+1); if c_a=1 either b_a is allowed. This is exactly the no-adjacent-ones language, or the legal-bit language of Zeckendorf with the spatial and time zeros distinguished. Put B_0=B_1=0 and B_(a+1)=b_a. The map from e to B above is the binomial transform of f_0=f_1=0 and f_(j+1)=e_j; its inverse is itself modulo two. This proves exact causality and the fiber statement, not just an example.

For dyadic P, take b P-periodic and choose b_(P−1)=0, which the condition c_0=0 always permits. Then B is P-periodic even at 0, and the binomial kernel in time with column index below P is P-periodic by Lucas. Use the first P values to invert the unit triangular Pascal block; no larger column is needed. For the one-hot trace at a=P−1, b_(P−2)=1 is the only nonzero entry in each period for any such support, and f_(P−1)=XOR_(i<P) B_i=1. Even if one first allows finite support larger than P−1, a P-periodic c with that sole one only leaves b at times a≡P−1 free. Any finite support below P−1 implies B P-periodic and B_0=0, so forces that same f_(P−1)=1. This proves sharpness of the uniform support cutoff. If e is eventually 0, the Pascal sum is dyadic-periodic; if e is eventually 1, complement the finite coefficient corrections against the all-ones binomial transform, which vanishes in positive rows. In either case b is dyadic-periodic from a=0 and b_0=0 resets the wall once per period, so the physical trace from a=1 is dyadic-periodic.

## Pay for the first missing prime color

The first 1 of e, at index j≥1, makes the first 1 of b at the same index, and makes the first reheat at physical depth j+2. In the A=6 model, read integers following the initial gap 4 modulo 5. A zero letter adds 1, a one letter adds 2. If the integer before 4 is nonzero, the residue after 4 belongs to {1,2,3} when it is also nonzero. Starting at residue 1 one can use three zeros, then must use a one; any other allowed start gives fewer zeros. Thus j≤3. Equality uses initial residue 2 before the 4 and repeats the four-letter word 0001 after it: 1→2→3→4→1. Modulo 3 choose initial residue 1, so 4 moves to 2 and all subsequent gaps stay there. These initial congruences combine by CRT. The example asserts avoidance modulo 3 and 5 only, not consecutive primes.

There is also a strict language-entropy drop: first-return paths to residue 1 in the mod-5 graph have lengths 3,3,4, and no path can avoid this state for more than three edges. Their generating function has denominator 1−2z³−z⁴. The admissible top words are O(lambda^N), with lambda>1 solving lambda^4=2lambda+1, smaller than the golden ratio. The wall reports cannot have more distinct traces than admissible top words of the same causal length. This gives a concrete next filter: sum over the free b-bits before screening the inverse Pascal word, not after forgetting them. It is a necessary arithmetic test only.

## Exact replay
Checks 1,012 distinct periodic words at P=2,4,8,16 against both positive alphabets over three periods, totaling 97,868 time checks.

```js
let checks=0, words=0;
function test(c,A){
 const P=c.length;
 const b=c.map((v,i)=>v?0:c[(i+1)%P]);
 const bn=b.map((_,i)=>b[(i+P-1)%P]);
 const E=b.slice(0,P-1).map((_,j)=>bn.reduce((z,v,i)=>(i&(j+1))===i?z^v:z,0));
 if(E[0])throw Error('endpoints');
 let g=[4,...Array.from({length:3*P+2},(_,i)=>A+6*(E[i]||0))];
 let w=[1,3,5,7];
 for(let d=0;d<=3*P;d++){
   if(d>=2&&(w.some(v=>v!==1+2*c[(d-1)%P])||g[0]!==2+2*b[(d-1)%P])) throw Error(JSON.stringify({P,A,d,c,g,w,b,E}));
   w=w.map(v=>Math.abs(v-g[0]));
   g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));
   checks++;
 }
}
for(const P of [2,4,8,16])for(let mask=0;mask<2**P;mask++){
 if((mask&3)||(mask&(mask>>1)))continue;
 let c=Array.from({length:P},(_,i)=>(mask>>i)&1);
 for(const A of [2,6])test(c,A);
 words++;
}
if(words!==1012||checks!==97868) throw Error(JSON.stringify({words,checks}));
```
