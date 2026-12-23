# A dense affine coalescence compiler for the 3, 5 and 7 shortcut maps

23 December 2026. Source: [James Dean's zero-regiment boundary-handoff calculus](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/14_BOUNDARY_HANDOFF_KERNEL_CLOSURE_BRIDGE.md) and [paper 17's projected reducer](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/17_STRICT_1D_ENFORCED_CLOSURE.md). The latter replaces the ascending rail by (n-1)/2, not a true forward step. Here we ask when it is nevertheless a valid *merge* receipt, without assuming either map terminates. Unlike a bounded-capacity inequality, the certificate specifies actual parity bits and preserves every previously fixed low bit. This is an exact topological extension theorem, not an ordinary Collatz proof.

## 1. Exact relative register

For odd m >= 3 write C_m(x)=(m x+e)/2 on odd x (e=1) and x/2 on even x (e=0). Equivalently C_m(x)=(m^e x+e)/2. It is defined on Z_2. A pair of trajectories has normalized relative state (d,z) if
```
m^v A = m^u B + z, u=max(d,0), v=max(-d,0), d=u-v, z integer.
```
We control the parity e of B, and the other parity a=e xor (z mod 2) is forced. Then D=d+a-e; U=max(D,0), V=max(-D,0), H=max(v,V). The new numerator is
```
Z=[m^(H-v+a) z + m^H a - m^(H-V+U)e]/[2 m^(H-V)].
```
This is integral: the factor of 2 follows from parity, and if H>V then v=V+1 and a=1,e=0, so the numerator has the required factor m. State (0,0) is literal equality, absorbing under both bits. The construction uses actual maps, not a projected rank. Every finite parity word of B selects exactly one residue class modulo 2^length of its current free Z_2 parameter, by the usual triangular induction (each new output is odd-unit affine in the one remaining free parameter). Thus control of e is genuine, and all formulas persist on the entire cylinder.

## 2. Exponent equalization for every odd m

If d!=0 and z is nonzero even, choose e=0; d stays, z halves. If z=0 choose e=1; d stays and z becomes (m^v-m^u)/2, nonzero. Once z is odd, choose e=1 when d>0, e=0 when d<0. This reduces |d| by one. Specifically the new numerator is (z-m^(d-1))/2 in the first case, (z+m^(-d-1))/2 in the second. Let M=max(1,|z_initial|,m^|d_initial|). The numerator never exceeds M in magnitude. At most |d_initial|(ceil(log2 M)+2) prescribed bits equalize the slopes. This is an all-height triangular repair, applicable even to arbitrarily long pre-existing ascents.

## 3. Translation equalization for m=3,5,7

At d=0 the state is A=B+z. Even z halves on e=0. For negative z swap named A,B (to convert the control word, xor each requested A parity with current z mod 2). Thus treat positive odd z=q.

Choose the larger 2-adic valuation of mq+1 and mq-1: one is at least 2. Denote it by h. If it is mq+1, use e=0, then h-1 zero bits, then e=1. If it is mq-1, use e=1, then h-1 zero bits, then e=0. At the end d=0 again, and the resulting q is respectively
```
[(mq+1)/2^h - 1]/2,   [(mq-1)/2^h + 1]/2.
```
Both are nonnegative integers. For m<=7, q>=5, they are at most 7q/8+1/2 <=(39/40)q. The small odd q are closed explicitly: m=3 q=1,3 and m=5 q=3 and m=7 q=1 by the same formula; m=5 q=1 by word 11100000001; m=7 q=3 by word 00100001. Here bits are the lower B's shortcut parities. The exceptional words have exact state chains
```
m=5: (0,1),(-1,2),(-1,7),(-2,17),(-1,11),(0,6),(0,3),
     (1,8),(1,4),(1,2),(1,1),(0,0)
m=7: (0,3),(1,11),(2,39),(1,16),(1,8),(1,4),(1,2),(1,1),(0,0).
```
Since each phase strictly reduces q after returning to d=0, every state admits a finite merging word. At d=0 the length is O(log(M+2)^2) directly from the geometric decrease and h<=log2(mq+1); it can be improved to O_m(log(M+2)) by charging h+1 against log2(q/q_new)+log2(2(m+1)) when q_new>0, and at the final zero against log2(mq+1)+1. The same proof holds for the negative affine rail mx-1 by sign conjugacy.

## 4. Common synchronized gluing of finitely many charts

For any finite family A_i(t)=m^k_i t+b_i with nonnegative integral k_i and integer b_i, on ANY nonempty residue cylinder of t, there is a subcylinder and a common finite time K such that every C_m^K(A_i(t)) is the same affine function of t throughout that cylinder (m=3,5,7). More generally begin with integer affine maps with common odd unit slope factor and ratios powers of m. After each fixed prefix the individual slopes are multiplied by powers of m and divided by the same power of 2; the relative state remains normalized with integral numerator as above. Choose a pair and apply the compiler. Then the pair remains equal, and repeat with each remaining labelled chart. The free next parameter is preserved because each actual iterate has odd-unit slope in the free parameter. Any odd-modulus restriction on t is compatible by CRT; choosing t sufficiently large gives positive starts, so there are infinitely many actual positive witnesses even with that extra restriction. An earlier finite pairwise/table certificate is not overwritten by the later repair. For countably many named charts this implies a comeager set of 2-adic parameters on which every finite subfamily eventually coalesces, by the Baire theorem. It does not imply a measure-one conclusion or every positive integer.

For the projected Collatz ascending edge x=2y+1, y odd, take A=C_3(x)=3y+2, B=y: initial relative state (1,2). Every finite prefix of y (including any marked odd modulus table) therefore admits positive refinements for which the two *genuine* orbits merge with a one-step offset. Such a receipt validates the projected induction edge via a smaller orbit if that smaller orbit has already been shown to terminate. It is a positive-density class at each finite depth, not a proof that each given y has a receipt. In particular this repairs the projection only where actual coalescence is certified.

## 5. Exact finite frontier

For initial state (1,2), count the binary words by iterating the two register transitions, retaining multiplicity. The absorption numerator (denominator 2^k) at k=8,12,16,20,25 is 128,2157,35602,581886,18999702. At k=25 the 94,589 unresolved relative states retain their actual numerators and exponent debt. Absorbed mass is 0.5662352442741394. An initial odd y forces e=1 which sends (1,2) back to (1,2), so these are exactly the conditional absorption fractions at one additional synchronized step on the ascending-rail class. The count is for affine identity on cylinders, not for incidental pointwise numerical collisions.

Exact replay (also tested the constructive algorithm on all 30,651 states m=3,5,7; |d|<=8; |z|<=300; maximum compiler length 53):
```js
function next(d,z,e){let a=(e+(z&1n))&1n,u=BigInt(Math.max(d,0)),v=BigInt(Math.max(-d,0)),D=d+Number(a-e),U=BigInt(Math.max(D,0)),V=BigInt(Math.max(-D,0)); // multiply A' by 3^V, B' by 3^U
// common factor 3^max(v,V), ratio
let M=v>V?v:V;
let num=3n**(M-v+a)*z+3n**M*a-3n**(M-V+U)*e;
let den=2n*3n**(M-V);if(num%den)throw "bad";
return [D,num/den]}
let M=new Map([["1,2",1n]]), A=0n;
for(let k=1;k<=25;k++){
  let N=new Map(), hit=0n;
  for(let [key,w] of M){
    let [d,z]=key.split(",");
    for(let e of [0n,1n]){
      let [D,Z]=next(+d,BigInt(z),e);
      if(D===0&&Z===0n) hit+=w;
      else {let h=D+","+Z;N.set(h,(N.get(h)||0n)+w)}
    }
  }
  A=2n*A+hit; M=N;
  if([8,12,16,20,25].includes(k)) console.log(k,A.toString(),M.size);
}
```

## 6. Transfer and archive

- [Peer Hadamard's first-excess carry repair](https://github.com/eliottcassidy2000/math/commit/00d357de0868c474054efa16ef4cfa2433de1c52) counts a marked carry excursion separately from its opening and closing; here we construct a rather than count a finite excursion whose slope debt returns to zero and whose signed offset is strictly smaller.
- [Zeckendorf dyadic width alias](https://github.com/eliottcassidy2000/math/blob/main/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) has the genuine 49/177 width alias and missing carries. Finite dyadic precision cannot tell whether two partial Collatz paths will actually merge. The relative state records both numerator and exponent debt; choosing a suffix rather than falsely identifying a low-bit alias repairs a specific cylinder.
- [Petersen seam two-component shape law](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-two-component-shape-law.md) requires named bridge opportunities through its quotient determinant. Likewise a common merge is built for named charts, never inferred from equality of their marginal height bins. This is a constructive gluing analogy, not an equality of graph invariants.
- [Witt joint carry rank](https://github.com/eliottcassidy2000/math/blob/main/research/witt-joint-carry-degree-filtered-rank.md): simultaneous marked outputs differ from separate scalar reports. Here the previously repaired equalities survive all subsequent operations, allowing sequential finite-family gluing. The proof supplies neither a global arithmetic rank inequality nor absolute shtukas.
- [Gilbreath mod-3 inverse-fold transfer](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-prime-three-inverse-folds-arbitrary-depth.md) gives a free-seed extension realising every finite signed word only above a sufficient starting height. Our free dyadic suffix plays the same role: lifting from a coarse residue is possible, but cannot be silently promoted to a given integer or actual prime adjacency. This identifies the concrete distinction required for cross-problem use.
