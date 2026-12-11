# A second Pell family reaches the sixth Pollock position, but the two clocks do not align

**Proved:** infinitely many centers in the five-target bank admit the new target Nₘ+4 with five distinct positive tetrahedral summands. This leaves Nₘ+2 unproved at those centers. The previous explicit Pell family for +2 and the new smallest-step Pell family for +4 are **disjoint modulo 5**. A different step removes that particular obstruction, but does not prove a common center or Pollock's conjecture.

Use T(x)=(x³−x)/6, Q₀=32264 and Nₘ=5T(m)+16132m from the [five-consecutive result](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md). With offset moments S,Q,C, the exact identity is

    6(ΣT(m+v)−5T(m))=(3m²−1)S+3mQ+C.

The four fixed tuples at j=−1,0,1,3 give S=0,Q=Q₀,C=6j for all m≥128. On the escaped quotient S=−1,Q=m+Q₀ the jth target instead requires C=6j−1.

## 1. The exceptional mark and an exact divisor decoder

By the [3-adic separator](cauchy_one_endpoint_quadratic_switch_paths_pollock_separator_20261211.md), for j=4 there are four offsets congruent to −1 mod 3 and one exceptional offset s≡3 mod9, and Q≡4 mod9. For j=2 with Q≡4 mod9 the same exceptional residue occurs, but the four other offsets are three +1 and one −1 mod3. Indeed C=11 gives plus count minus minus count equal to 2; Q≡1 mod3 forces four nonzero residues. Writing the zero-class offset as 3h and using S=−1 then gives C≡−7−9h mod27, hence h≡1 mod3.

Take the marked singleton s, and write the remaining pairs as (r±A)/2 and (u±B)/2, with integer doubled centers and radii. The data are

    t=r+u=−s−1,   D=r−u,
    K=A²+B²=2(Q−s²)−(t²+D²)/2,
    D(A²−B²)=H_j(s,Q):=(s+1)(2Q−5s²+2s−3)+16j.

For the last equality use 4(C−s³)=r³+u³+3rA²+3uB², substitute K, and cancel the D² term. For D≠0 the inverse is exact: take a divisor D of H_j of the same parity as t, require K≥0, read the two squares (K±H_j/D)/2, and impose A≡r, B≡u mod2 and positivity of the resulting indices. D=0 instead needs H_j=0 and a compatible two-square sum K. Changing the pair order lets one take D≥0.

For j=4 each pair consists of two −1 residues, so D≡A≡B≡0 mod3. Therefore 27 divides H₄. Also gcd(D,s+1) divides 64 when D≠0. If H₄=0, then s+1 divides 64 and is 4 mod9, forcing s=3 or −33 and Q=13 or 2758 respectively. The latter is not possible because Q≡S mod2. So above Q=13 the divisor is nonzero. More importantly **+2 and +4 cannot share the same marked singleton and the same unordered pair of centers**: a common nonzero D would divide H₄−H₂=32 yet be divisible by 3; D=0 would require both H values to vanish. This excludes a common marked chart, not an actual six-target run.

## 2. A Pell family at +4 with sharp leading radius

Set s=3 and write the two actual centers as d−1 and −d−1, with actual radii A,B (not doubled in this section). The norm and moment become

    (d−1)A²−(d+1)B² = 2d²,
    Q = 2(A²+B²)+4d²+13.

For a small-gap seed (a,b) with a−b=e, the first equation is equivalent to

    X²−(e²−4)d²=−e²,      b=((d−1)e+X)/2,    a=b+e.

One inner norm step gives A=da+(d+1)b, B=(d−1)a+db. The matrix preserves the norm by expansion. At e=3 start (X,d)=(6,3) and iterate (X,d)↦(9X+20d,4X+9d). The parities make the seed integral, and the outer unit preserves −9. Set m=Q−Q₀ after the inner step. Then

    w=(3,d−1−A,d−1+A,−d−1−B,−d−1+B)

has S=−1,C=23 and hits Nₘ+4. The five offsets are distinct and the corresponding indices positive for all sufficiently large iterates: A,B are positive of order d², their difference A−B=a+b exceeds 2d for large d, and m is of order d⁴. The first positive center in this sequence is m=741576803, with w=(3,−13699,13799,−13534,13430). Together with the four fixed tuples it gives the exact hits j=−1,0,1,3,4: five positions in a six-integer interval. Neither existence nor nonexistence at the remaining position j=2 is asserted on this family.

More generally, with e>2 fixed and X>0 along a growing orbit, put q=e+√(e²−4). Then a+b=qd+O(1), A+B=2qd²+O(d), and √m/2=(A+B)/2+O(1). The radius is d−1+A for large d; its excess over √m/2 is (1+q/2)d+O(1). As q+4/q=2e, this is

    radius = √m/2 + (√(e+2)/2)m^(1/4) + O_e(1).

In particular e=3 attains the second-order coefficient √5/2. The leading constant 1/2 is sharp for +4: the earlier small-box argument applies with residual C=23 if S=−1; S=0 would force Q=Q₀ for large m by positivity and then C=24, which the exact Q₀, S=0 census excludes. In the box of radius R=√m/2−1, S can only be 0 or −1, and the S=−1 inequalities Q≥m−R/3 and Q≤4R²+1 still contradict each other. No claim of second-order optimality.

## 3. The two explicit families cannot align, but step 39 removes that one obstruction

For the old +2 Pell family the outer matrix cycles through (4,3),(4,2),(2,0) mod5. The old moment polynomial gives Q≡0 in all three states. For the new e=3 chart X≡±1 mod5 by the outer equation. Evaluating its inner norm step at both signs and the five residues d gives Q∈{2,3} mod5, so **no choice of seed in that e=3 one-step chart can align with the published +2 clock**.

At e=39, X=11334,d=291 satisfies X²−1517d²=−1521 and yields Q≡0 mod5 after the inner step. The outer unit 29601+760√1517 has norm one and acts as the identity mod5. It preserves d odd and X even, so there is an infinite retuned +4 family in the old clock's mod-5 class. This removes precisely the displayed obstruction, not the other local requirements or the equality of integer Q. The attainable radius coefficient for this retuning is √41/2.

In fact the retuned e=39 orbit still cannot align, now modulo 13. The old outer states are (4,3),(12,11),(8,8),(9,10),(1,2),(5,5) mod13 and each decodes Q≡4. The retuned states are (11,5),(10,1),(2,8),(3,12) and each decodes Q≡10. Both lists are closed cycles. Thus changing the step to fit one prime can simply move the obstruction to another.

## 4. No constant cubic family with two opposite affine pairs

There is also a qualitative reason to use a varying norm. Suppose offsets were affine in one integer parameter, with fixed singleton s and linear parts arranged as two opposite pairs. A single varying pair would have center zero for the total cubic to be constant. Such a pair is impossible in the j=4 residue pattern: opposite offsets give either a +1 residue or two zero residues. If both pairs vary, keep doubled centers r,u and put δ=s+1. Their nonzero slopes cancel the quadratic coefficient only when ru<0 and −ru is a rational square. The linear coefficient then shows their doubled radii can simultaneously be made zero at one rational parameter value (the ratios of intercept to slope agree). Evaluate the cubic polynomial identity there, obtaining

    32 = δ[(δ−2)²+ru].

The marked singleton must be exceptional, because otherwise δ is divisible by 3. Hence δ≡4 mod9, and δ|32 forces δ=4 or −32. At δ=4 one gets ru=4, impossible by sign; at δ=−32 one gets −ru=1157, not a square. This only excludes the indicated opposite-pair affine rays; it does not classify arbitrary one-parameter curves in the fixed cubic slice.

## Inputs and archival transfers

- The current noncommuting group-report and Fano-omission discussions distinguish necessary separate checks from a physical joint recovery. The exact analogue here is to retain s,D and Q in the same chart, not multiply marginal congruence success rates. Hardy's new mixed-prime ear phase and Ramanujan's all-odd internal-mark bank suggest changing the actual marked singleton and then rechecking the joint image. The +2 rooted tournament family and the Moore fractional completion are different height/realization problems, not existence inputs here.
- [March S179: permutohedron versus the 24-cell](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e) compares objects with the same visible size but different marks. Likewise Q is an unmarked projection; the exceptional singleton and partition into pairs are retained before the exact inverse.
- [June S31au: signed Pell/imaginary wall](https://github.com/eliottcassidy2000/math/commit/ed2756894e6f9466810c2525cf2c6749129ad31c) distinguishes the trace sign from a norm magnitude. Here the outer negative norm and the inner positive form are not interchangeable.
- [July S221: affine rungs in exact count coordinates](https://github.com/eliottcassidy2000/math/commit/1cd4616f8d255d9c5829ba44a39f43d0210cb77c) isolates a short integer relation instead of extrapolating a count. The exact divisor difference here is 32; the alignment question survives after only one tested local obstruction is removed.
- The companion [rank-two affine cancellation classification](https://github.com/eliottcassidy2000/math/commit/4853a663d541cf9a14d5759a46bee4e223c15db7) motivates examining paired directions, but is about cancelling the leading cubic, not imposing the specific constant +4 residual.

Next: hit a common integer Q with two genuinely different partitions, using the simultaneously admissible marked divisor equations, or let the second witness change the exact Q quotient. Simultaneous agreement modulo 5 and 13 is a useful next filter, not a sufficient condition.

## Exact replay

```js
function replay(){

const ck=(v,msg)=>{if(!v)throw Error(msg)};
const m5=x=>(x%5n+5n)%5n;
const sum=(xs,k)=>xs.reduce((a,x)=>a+x**BigInt(k),0n), T=x=>(x*x*x-x)/6n;
const old=[[-1n,[-127n,-2n,1n,1n,127n]],[0n,[-114n,-56n,0n,56n,114n]],
           [1n,[-127n,-1n,-1n,2n,127n]],[3n,[-117n,-51n,5n,45n,118n]]];
const oldNorm=(X,Y)=>{const c=(Y-1n)/2n,b=2n*c+X/2n,a=b+2n;
  const A=(2n*c+1n)*a+2n*(c+1n)*b,B=2n*c*a+(2n*c+1n)*b;
  return 2n*(A*A+B*B)+Y*Y+2n;
};
for(const [X,Y] of [[4n,3n],[4n,2n],[2n,0n]]){
  const half=z=>z*3n%5n, c=half(Y-1n),b=2n*c+half(X),a=b+2n;
  const A=(2n*c+1n)*a+2n*(c+1n)*b,B=2n*c*a+(2n*c+1n)*b;
  ck(m5(2n*(A*A+B*B)+Y*Y+2n)===0n,"old mod 5");
}
const targetResidues=new Set();
for(const X of [1n,4n])for(let d=0n;d<5n;d++){
  const b=(3n*(d-1n)+X)*3n,a=b+3n,A=d*a+(d+1n)*b,B=(d-1n)*a+d*b;
  targetResidues.add(Number(m5(2n*(A*A+B*B)+4n*d*d+13n)));
}
ck([...targetResidues].sort().join()==="2,3","chart mod 5");
function construct(e,X,d){
  ck(X*X-(e*e-4n)*d*d===-e*e,"outer norm");
  const b=((d-1n)*e+X)/2n,a=b+e,A=d*a+(d+1n)*b,B=(d-1n)*a+d*b;
  ck((d-1n)*A*A-(d+1n)*B*B===2n*d*d,"inner norm");
  const w=[3n,d-1n-A,d-1n+A,-d-1n-B,-d-1n+B],Q=sum(w,2),m=Q-32264n,N=5n*T(m)+16132n*m;
  ck(sum(w,1)===-1n&&sum(w,3)===23n&&Q%9n===4n,"moments");
  const h=4n*(2n*Q-42n)+64n;
  ck(4n*d*(4n*A*A-4n*B*B)===h,"marked divisor inverse");
  return {m,N,Q,w};
}
let X=6n,d=3n,first=null,checks=0;
for(let k=0;k<64;k++){
  [X,d]=[9n*X+20n*d,4n*X+9n*d];
  const {m,N,Q,w}=construct(3n,X,d);
  ck(Q%5n===2n||Q%5n===3n,"new mod 5");
  ck(new Set(w).size===5,"distinct");
  if(first===null)first=[m,N,w];
  for(const [j,v] of [...old,[4n,w]]){
    ck(v.every(x=>m+x>0n)&&v.reduce((a,x)=>a+T(m+x),0n)===N+j,"representation");
    checks++;
  }
}
for(const [X,Y] of [[4n,3n],[12n,11n],[8n,8n],[9n,10n],[1n,2n],[5n,5n]]){
  const c=7n*(Y-1n),b=2n*c+7n*X,a=b+2n;
  const A=(2n*c+1n)*a+2n*(c+1n)*b,B=2n*c*a+(2n*c+1n)*b;
  ck((2n*(A*A+B*B)+Y*Y+2n)%13n===4n,"old mod 13");
}
for(const [X,d] of [[11n,5n],[10n,1n],[2n,8n],[3n,12n]]){
  const b=7n*((d-1n)*39n+X),a=b+39n,A=d*a+(d+1n)*b,B=(d-1n)*a+d*b;
  ck((2n*(A*A+B*B)+4n*d*d+13n)%13n===10n,"retuned mod 13");
}

let X39=11334n,d39=291n;
for(let k=0;k<10;k++){
  const {Q}=construct(39n,X39,d39);
  ck(Q%5n===0n,"retuned mod 5");
  [X39,d39]=[29601n*X39+760n*1517n*d39,760n*X39+29601n*d39];
}
return {checks,first:first.map(x=>Array.isArray(x)?x.map(String):String(x))};

}
console.log(replay());
```
