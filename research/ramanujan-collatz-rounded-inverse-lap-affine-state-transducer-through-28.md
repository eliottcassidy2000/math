# Exact affine-state transducer for rounded inverse laps, through 28 laps

Extends the pinned Plasma [floor-partner proposition](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L1210-L1275) and Lagrange's endpoint-valid and primitive renewal observations. Let F(x)=floor(4x/3). Count A_r the classes x mod3^r for which T^(2r)(F^r(x))=x with exactly r odd departures. This differs from requiring that every individual rounded lap gives a local actual return.

## A two-register exact quotient

Read the rounded path backwards from y=F^r(x), with each rounded site y=4m+e, e∈{0,1,2}. Its next rounded site is R(y)=(3y+e)/4. Every length-r tape of e in {0,1,2} corresponds to exactly one source residue mod3^r (the individual forward F lifts are affine with unit multiplier 4 at the next ternary precision).

Compare the actual two-step T path to the rounded one by writing z=3^s y+b, with s the excess odd count and b∈3^(-max(0,-s)) Z. Initially (s,b)=(0,0). If v=z mod4, the actual two-step affine form is
    T²(z)=(3^j z+C_v)/4,
    j=(0,1,1,2)_v, C_v=(0,1,2,5)_v.
Since powers of 3 are units modulo4, the next rounded read e and state uniquely determine v. The next state is
    s'=s+j-1,
    b'=(3^j b+C_v-3^s' e)/4.
Thus simultaneous endpoint and clock equality is exactly a return to (0,0). Primitive blocks are first returns to that state. Every transition has an actual source marker; counting merged states adds multiplicities rather than asserting identical histories. The two parity steps are essential: y mod4=0 has actual 00 only if the current relative chart is identity.

For integer-only implementation put B=3^max(0,-s)*b, an integer. If s,s'>=0, B'=(3^j B+C_v-3^s' e)/4; otherwise s,s'<=0 and B'=(3B+C_v*3^(-s')-e)/4 (including transitions through s=0). Reverse edges follow by solving these linear equations for integer B and checking the actual residue v. This yields a compressed meet-in-middle algorithm.

## Exact extension through 28

At-depth 20 the forward graph has only 1,064,880 states, compared with 3^20 words; at backward depth 8 there are 43,184 states. Counting forward and backward multiplicities and dotting them gives all return counts through 28, without enumerating 3^28 starting residues. First 14 agree with the independent primitive counts already posted.

```
r : A_r              primitive P_r
15: 1017470          44903
16: 2849995          121385
17: 8020998          333097
18: 22672400         925184
19: 64330093         2588492
20: 183125442        7279923
21: 522771343        20557582
22: 1496086833       58232313
23: 4291281996       165513915
24: 12335305953      472275599
25: 35531560954      1352558558
26: 102553175519     3885469377
27: 296561884708     11190130708
28: 859145117194     32298029237
```
The primitive row is recovered by the exact first-return identity A=1/(1-P), A_0=1 (each return resets the relative state, and the next ternary input is free). In particular the finite polynomial through degree28 satisfies P_<=28(1000/2808)>1, verified by integer cross multiplication. Concatenating only these primitive blocks gives an exponential lower rate strictly greater than 2.808, stronger than the previous 2.68 lower rate. The upper bound 3 remains open. In fact P_<=28(1/3)≈0.7980 and A_28/3^28≈0.03756; these do not resolve whether A_r has a strict sub-3 exponential rate or a slower decay.

## Replay

```js
const p3=Array.from({length:40},(_,i)=>3**i),J=[0,1,1,2],C=[0,1,2,5],m4=x=>((x%4)+4)%4;
function put(R,s,b,w){let L=R.get(s);if(!L)R.set(s,L=new Map);L.set(b,(L.get(b)??0)+w)}
function stepF(M){
 let R=new Map;
 for(let [s,S] of M)for(let [b,w] of S){
  let a=p3[Math.max(s,0)],d=p3[Math.max(-s,0)];
  for(let r=0;r<3;r++){
   let v=m4(m4(a*r+b)*m4(d)),j=J[v],t=s+j-1;
   let bb=s>=0&&t>=0?(p3[j]*b+C[v]-p3[t]*r)/4:(3*b+C[v]*p3[-t]-r)/4;
   if(!Number.isSafeInteger(bb))throw Error("integer");put(R,t,bb,w);
  }
 }return R;
}
function stepB(M){
 let R=new Map;
 for(let [t,S] of M)for(let [b2,w] of S)for(let r=0;r<3;r++)for(let v=0;v<4;v++){
  let j=J[v],s=t-j+1,bb=s>=0&&t>=0?(4*b2-C[v]+p3[t]*r)/p3[j]:(4*b2-C[v]*p3[-t]+r)/3;
  if(!Number.isSafeInteger(bb))continue;
  let a=p3[Math.max(s,0)],d=p3[Math.max(-s,0)];
  if(m4(m4(a*r+bb)*m4(d))!==v)continue;put(R,s,bb,w);
 }return R;
}
const init=()=>new Map([[0,new Map([[0,1]])]]);
let F=init(),B=init(),Bs=[B],A=[1];
for(let n=1;n<=8;n++){B=stepB(B);Bs.push(B)}
for(let n=1;n<=20;n++){
 F=stepF(F);A[n]=F.get(0)?.get(0)??0;
 if(n===20)for(let j=1;j<=8;j++){
  let a=0;for(let [s,R] of Bs[j]){let FF=F.get(s);if(FF)for(let [b,c] of R)a+=c*(FF.get(b)??0)}
  if(!Number.isSafeInteger(a))throw Error("count");A[n+j]=a;
 }
}
const P=[0];for(let n=1;n<A.length;n++){let v=A[n];for(let k=1;k<n;k++)v-=P[k]*A[n-k];P[n]=v}
if(A[28]!==859145117194||P[28]!==32298029237)throw Error("count");
let z=0n;for(let i=1;i<=28;i++)z+=BigInt(P[i])*1000n**BigInt(i)*2808n**BigInt(28-i);
if(z<=2808n**28n)throw Error("rate");
```
At these depths all intermediate integer magnitudes and counts in this implementation are within the exact JS integer range; use BigInt for a further extension.

Three archive lenses: [two-table coprime arrow seams](https://github.com/eliottcassidy2000/math/blob/c6c07a2f47c4d30c73248c000913a622543ff721/research/collatz-two-table-rails-coprime-arrow-seams.md) distinguishes the actual path from a shared grid; [named return addresses](https://github.com/eliottcassidy2000/math/commit/364127c874fbbcb11002bea878caf45359dde534) preserves the clock at a cut; [primitive-return positive cone](https://github.com/eliottcassidy2000/math/blob/af802fd449e384c5fc1d2e71f0b8ce4d984f0af5/research/ramanujan-collatz-primitive-return-positive-intercept-and-four-mismatch-closure.md) supplies an analogous relative slope/intercept controller, though the new rounded rail uses a different deterministic transition.

Next: a provable primitive-tail upper bound or a uniform return-probability estimate using the two-register state; the finite table and lower asymptotic rate do not imply an upper rate below3, a density claim on divergent ordinary orbits, or a proof of Collatz.
