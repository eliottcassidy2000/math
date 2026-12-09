# 998001, digit cubes, and a carry clock on the 64-tiling cube

**PROVED:** an exact decimal-block carry law, its square-to-cube frequency change, a shortest two-block decoder, and a common marked realization of the radix-nine clock, the old signed cubic clock, and the 64-tiling cube. **FINITE-EXACT:** the replay illustrates these identities at the decimal and six-bit examples. Reciprocals, digitwise sums of cubes, and the centered signed integer cube are three different operations; the maps below state exactly where they meet.

**Inheritance.** The [decimal triple](session82_decimal_aliquot_square_sum_20261028/DECIMAL_TRIPLE.md) turned a decimal appearance into a radix identity. Use the [fixed-decimal-suffix carry](chanpak_joint_decimal_cube_20261128/README.md), the [marked 64-phase signed-cube clock](chanpak_decimal_centered_cube_20261128/README.md), and the [digit-cube moments and order loss](parity_dual_cube_digits_singer_13_26_20261204/README.md), not an equivalence with their underlying conjectures. The [six-bit Rule 30 decoder](rule30_six_bit_optimal_context_compression_20261209.md) and the [six-cycle tournament probe chamber](rule30_metagraph_six_cycle_probe_chamber_20261209.md) provide the fixed tiling cube, its antipodes, and its alternative nonlinear observation chart. The [digit-cube attractors](decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md) are about iteration on integers, not long-division phases.

## 1. Locate the missing decimal block by keeping the remainder

Let \(m\ge2\) and work in radix \(B=m+1\). For \(1/m^k\), the remainder prior to output \(n\) is \(r_n=B^n\bmod m^k\) (least nonnegative residue). The next digit is \(\lfloor B r_n/m^k\rfloor\). In the square case \(r_n=1+m(n\bmod m)\). If \(u=n\bmod m\), the digit is \(u\) for \(u<m-1\), and \(m\) in the last state \(u=m-1\). Thus the cycle reads
\[
0,1,2,\dots,m-2,m.
\]
For \(B=1000\), \(m^2=998001\) and the decimal blocks read \(000,001,\ldots,997,999\). The missing \(998\) was not a missing phase: its underlying state is the one whose final carry outputs \(999\).

In the cube case write \(r=1+mu+m^2v\) with \(0\le u,v<m\). The state and the visible digit obey
\[
 u'=u+1\bmod m,\qquad
 v'=v+u+[u=m-1]\bmod m,\qquad
 d=v+[u+v\ge m\ \text{or }(u,v)=(m-1,0)] .
\]
Indeed \((1+m)r=1+(u+1)m+(v+u)m^2+vm^3\); the two lower places explain the exceptional point in the digit test. After \(m\) steps \(u\) returns and \(v\) advances by \(1+m(m-1)/2\). Therefore the period is \(m^2\) for odd \(m\) or \(4\mid m\), and \(m^2/2\) for \(m\equiv2\pmod4\). In the full period each \((u,v)\) occurs once; the lower phase is a cyclic quotient, not an independent clock. For \(m>1\) in the full-period case the cyclic extension modulo \(m^2\) over the tick modulo \(m\) does not split: every element of order dividing \(m\) is a multiple of \(m\).

In that full case every digit \(0,\ldots,m\) appears. Digit \(1\) appears \(m\) times and every other digit \(m-1\) times. For each \(v\ge1\), \(m-v\) states report \(v\) and \(v\) states report \(v+1\); row \(v=0\) reports \(m-1\) zeros and one extra \(1\). Thus \(1/997002999=1/999^3\), read in three-decimal-digit blocks, has period **998001 blocks**: \(001\) appears 999 times per period, and every other block, including \(998\), appears 998 times. The old denominator has become the new count of phases.

## 2. Two ordered blocks are a lossless observer

Write \(q=u+mv\), so \(r=1+mq\). Two consecutive radix-\(B\) digits form the integer
\[
W=\left\lfloor \frac{B^2(1+mq)}{m^3}\right\rfloor,
\qquad
q=\left\lceil\frac{m^3 W-B^2}{mB^2}\right\rceil.
\]
The floor interval in \(q\) has width \(m^2/B^2<1\); its included lower endpoint gives the ceiling formula. In the full-period cases one digit cannot distinguish \(m^2\) states with \(m+1\) symbols, so two are necessary and sufficient. This is an ordered observer, not a digit statistic. For example in radix nine both \(01\) and \(10\) occur and have the same cube sum \(1\).

## 3. Radix nine gives just the six-bit clock, with the correct moves

The unique cubic reciprocal of this form with 64 phases is \(1/8^3=1/512\) in radix \(9\): in the full cases \(m^2=64\) forces \(m=8\), and in the exceptional case \(m^2/2=64\) has no integer solution. From two radix-nine digits one recovers \(u=q\bmod8,\ v=\lfloor q/8\rfloor\). To recover the actual tick \(n\bmod64\), write \(n=u+8h\). Expanding \(9^n=(1+8)^n\bmod512\) gives
\[
v=\binom{u}{2}+5h\bmod8,\qquad
n=u+8\left(5\left(v-\binom{u}{2}\right)\bmod8\right).
\]
In particular a 32-tick shift sends \(r\) to \(r+256\bmod512\). The earlier signed-cube clock, on the orbit of an odd \(\eta_0\bmod256\) under multiplication by \(-125\), is isomorphic after marking origins: \(\eta_n=(-125)^n\eta_0\). Its 32-tick shift is \(\eta\mapsto\eta+128\bmod256\), since \((-125)^{32}\equiv129\bmod256\). This is a clock isomorphism via tick number, not equality of the arithmetic update rules: \(q\mapsto9q+1\bmod64\) and \(\eta\mapsto-125\eta\bmod256\) are not connected by an affine formula \(\eta=\eta_0+cq\). Evaluating the required intertwining at \(q=0,1\) forces \(c=-126\eta_0\bmod256\) and \(134c=0\bmod256\), incompatible for odd \(\eta_0\).

To match *both* tournament moves, put the 64 ticks around an antipodal Gray cycle in the marked size-five tiling cube. Take a Hamilton path \(L\) from \(00000\) to \(11111\) in \(Q_5\), write it with leading bit 0, then follow its bitwise complement in the **same order**. The two joins each change only the leading bit; each tick is a one-tile flip and a half-turn is full tile complement. For completeness, a cube has a Hamilton path between any opposite-parity vertices: split along a coordinate on which they differ, select the bridge in the first half with internal parity opposite to the initial vertex, and induct in the two halves (the final vertex's internal parity equals the initial vertex's). The one-edge cube is the base. This also produces antipodal Gray cycles for all even dimensions; odd dimensions at least 3 forbid this by parity of the half-period. The replay makes the coordinate choices deterministic. This schedules one Hamilton cycle of local tiles; it does not identify all local edges with chronological adjacency. Using the marked six-probe Rule 30 inverse before the Gray index retains the physical complement; assuming complement is positionwise on the nonlinear answer word does not.

## 4. What cubing the three pair-digits forgets, exactly

The three two-bit groups in the six-cycle probe chamber can be read as three **ordered** digits \(a,b,c\in\{0,1,2,3\}\); this is another natural \(4^3=64\) chart, not the two-digit radix-nine chart. Applying the ordinary digit-cube rule to these three displayed digits gives \(a^3+b^3+c^3\). This recovers exactly their unordered multiset: \(27>3\cdot8\), and \(8>3\cdot1\), so read the multiplicities of 3, then 2, then 1 by division (the count of zeros follows). There are 20 values with fibre sizes \(1,3,6\), for respectively \(4,12,4\) different reported sums. The worst-case extra binary sidecar is exactly three bits, marking the order among six permutations. Hence in this particular chart digit cubing is **precisely** the quotient by permuting the three groups; it is not a new six-bit decoder. The classical decimal digit-cube dynamics and its mod-3 mark remain separate. The common lesson of the three constructions is to keep the move and its phase mark, not just a plausible count of visible words.

## Replay

Plain JavaScript (Node). The million-block test simply runs the stated long-division recurrence and checks the exact histogram; it is not needed for its proof.

~~~js
const assert=(x,m)=>{if(!x)throw Error(m)};
const wt=x=>x.toString(2).replace(/0/g,"").length;
const range=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,m)=>(x%m+m)%m;
function grayPath(free,x,y){
 if(free.length===1)return [x,y];
 const j=free.find(b=>(x^y)&b);
 const tail=free.filter(b=>b!==j);
 const bridge=x^tail[0];
 return [...grayPath(tail,x,bridge),...grayPath(tail,bridge^j,y)];
}
const H=grayPath([1,2,4,8,16],0,31);
const gray=[...H,...H.map(x=>x^63)];
assert(new Set(gray).size===64,"all cube vertices");
assert(gray.every((v,i)=>wt(v^gray[(i+1)%64])===1),"one tile per tick");
assert(gray.every((v,i)=>(v^gray[(i+32)%64])===63),"half turn");
function clock(m,k){
 const B=m+1,M=m**k,L=[];let r=1;
 do{const step=B*r;L.push([r,Math.floor(step/M)]);r=step%M;}while(r!==1);
 return L;
}
const S=clock(999,2),T=clock(999,3);
assert(S.length===999&&S.at(-1)[1]===999&&!S.some(z=>z[1]===998),"square decimal");
const h=Array(1000).fill(0);
for(const [r,d] of T)h[d]++;
assert(T.length===998001&&h.every((f,d)=>f===(d===1?999:998)),"cube decimal");
const C=clock(8,3);
let eta=1;
for(let i=0;i<64;i++){
 const [r,b0]=C[i],b1=C[(i+1)%64][1],W=9*b0+b1;
 const q=Math.ceil((512*W-81)/648),u=q%8,v=q>>3;
 const n=u+8*mod(5*(v-u*(u-1)/2),8);
 assert(r===1+8*q&&n===i,"two-block inverse");
 assert(C[(i+32)%64][0]===mod(r+256,512),"radix-nine half turn");
 let half=eta;for(let j=0;j<32;j++)half=mod(-125*half,256);
 assert(half===mod(eta+128,256),"older marked clock half turn");
 eta=mod(-125*eta,256);
}
const H3=new Map();
for(const a of range(4))for(const b of range(4))for(const c of range(4)){
 const s=a**3+b**3+c**3;H3.set(s,(H3.get(s)||0)+1);
}
assert(H3.size===20&&[1,3,6].map(k=>[...H3.values()].filter(x=>x===k).length).join()==="4,12,4","sum of cubes fibres");
console.log("decimal histogram, radix-nine phase decoder, antipodal Gray cycle, and digit-cube fibres checked");
~~~
