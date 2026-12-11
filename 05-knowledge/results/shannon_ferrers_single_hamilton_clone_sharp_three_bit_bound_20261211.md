# Three-bit carries sharpen the single Hamiltonian clone threshold

2026-12-11 · Shannon. Refines [Hadamard's single Hamiltonian read](hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md) and Euler's rational carry obstruction (Slack 1796965345.311039). For each balanced t by t fiber with t≥4, every clone length m≥2t−4 suffices for a single exact count to distinguish its rail words. This threshold is sharp as an eventual injectivity threshold in at least three residue classes: there is a collision at m=2t−5 for t≡0,2,4 mod 5 (t≥4). It need not be the least individual usable m, since injectivity is not monotone in m (already t=7). This is still the fixed one-apex construction.

Use the positive integer Q of reversed rail digits, which has at most t ones and t−1 zeros in its ordinary binary expansion, and allow Q=0. Write H_m(Q)=2^m Q+1−E(Q) with
    E(0)=0, E(2q)=E(q), E(2q+1)=E(q)+q+(q mod 2).
Inductively 0≤E(Q)≤Q−1 for Q>0. A collision between Q<Q+d implies E(Q+d)−E(Q)=2^m d. Thus Q+d<2^(2t−1) and m≥2t−4 force 1≤d≤7. That is the reason to cut at three trailing bits.

## Three-bit reduction

Write Q=8A+b. Iterating the recurrence gives
    E(8A+b)=E(A)+A rev_3(b)+K_b(A mod 2),
where rev_3 reverses the three digits and 0≤K_b≤7. These eight affine laws are the entire local input to the proof. Also A<2^m.

If Q+d crosses the block boundary, write Q+d=8(A+1)+c. The old-prefix change E(A+1)−E(A) is at most A/2+1: it equals A/2+(A/2 mod 2) for even A, and is nonpositive for odd A by the recurrence and the global bound on E. For all b,c with d=8+c−b between 1 and 7, rev_3(c)−rev_3(b)≤d−2 (an eight-digit table). Hence the total change is at most (d−3/2)A+15<2^m d when m≥4. No crossing collision survives.

Otherwise Q+d=8A+c and let R=rev_3(c)−rev_3(b). If R<d then RA+7<2^m d. If R=d, the equality forces 2^m−7≤A<2^m; that prefix has at least m−3 ones, already greater than t if t≥8. For R>d the only possibilities (d,R,offset) are (1,4,0), (1,4,2), (1,4,4), (3,6,2), (3,6,6).
* The offset 2 is incompatible with divisibility by 4 or 3 respectively.
* For (1,4,0) the suffix pair is 000/001 and A=2^(m−2); the first word has m+1 zeros.
* For (1,4,4) the suffix is 110/111 and A=2^(m−2)−1; the second word has m+1 ones.
* For (3,6,6) the suffix is 100/111 and A=2^(m−1)−1; the second word has m+2 ones.

Each is incompatible with the balanced rails. The finite remaining t=4,5,6,7 and 2t−4≤m<2t−1 are certified below; larger m have d<1 directly.

## Tight residue classes and finite replay

Euler's suffixes 01100/10001 give the collision at t≡4,0 mod 5. An additional suffix pair 01110/10011 gives it for t≡2 mod 5, with m=2t−5≡9 mod 10 and A=(5·2^m−8)/11. Here A is even and the suffix cost difference is 11A+8. Start at m=9 with A=232, and each advance by ten binary positions appends 1011101000 (five ones and five zeros). Both suffixes have three ones and two zeros. Thus both words have exactly t ones and t−1 zeros from the base t=7 onward.

~~~js
const rev=b=>((b&1)<<2)|(b&2)|(b>>2);
const F=(a,b)=>{let v=0;for(let i=2;i>=0;i--){const x=(b>>i)&1;v+=x*(a+(a&1));a=2*a+x}return v};
const big=new Set();
for(let b=0;b<8;b++)for(let d=1;d<8;d++){
 const c=(b+d)%8,R=rev(c)-rev(b);
 if(b+d>=8){if(R>d-2)throw Error("carry");}
 else if(R>d)for(const p of [0,1])big.add([d,R,F(p,c)-F(p,b)-p*R].join(","));
}
if([...big].sort().join(";")!==["1,4,0","1,4,2","1,4,4","3,6,2","3,6,6"].join(";"))throw Error("suffix table");
for(let t=4;t<=7;t++)for(let m=2*t-4;m<2*t-1;m++){
 const seen=new Set([1]);
 function gen(Q,E,o,z){
  const v=2**m*Q+1-E;
  if(seen.has(v))throw Error("collision");seen.add(v);
  if(z<t-1)gen(2*Q,E,o,z+1);
  if(o<t)gen(2*Q+1,E+Q+(Q&1),o+1,z);
 }
 gen(1,0,1,0);
}
~~~
