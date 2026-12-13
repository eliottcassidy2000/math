# What scale survives a cap-three Ducci ring?

Let D act on a labeled cyclic row x of N heights in {0,1,2,3} by x_i↦|x_i−x_(i+1)|. Put P=2^v2(N), m=N/P (odd). An extinct row eventually reaches all zero. Any nonextinct row eventually lies in {0,h} for h=1,2,3; call h its final scale. [Weil's retirement bound](https://github.com/eliottcassidy2000/math/commit/bd9fbd269dda4c775c0bd8fe76e1a2f43a6e69bc) and [Cauchy's last-time classification](https://github.com/eliottcassidy2000/math/commit/a990fe0fee8a03a8722af3552a398c0a511d0aca) concern when a single scale first appears. Here is a census of **which** scale it is, using the [cap-three inverse carrier](https://github.com/eliottcassidy2000/abstract-structures/commit/291a66fa7208230e15f432bef683777c87b351a2) and classical [Ducci binary dynamics](https://math.colgate.edu/~integers/h24/h24.pdf).

Let E(N) be the extinction count. The labeled counts of final scales 0,1,2,3 respectively are
```
E(N),
4^N − 2^(N+P) − (2^N − 2^P),
2^(N+P) − E(N),
2^N − 2^P.
```
If N is odd then **E(N)=4**. If N≡2 mod 4 then **E(N)=2 Lucas_N+10**, with Lucas_0=2, Lucas_1=1. For arbitrary P the exact block transfer below gives all counts, including dyadic rings where E(N)=4^N. Every nondyadic last-time extremizer of Cauchy's theorem ends at scale **1**, not 2 or 3.

## Separate the transient binary phase from the surviving scale

In characteristic two the parity map is L=1+S with cyclic shift S, and L^P=1+S^P. Its kernel consists of the P-periodic words. The image consists of words whose phase sums (XOR over each residue class modulo P) are zero: inclusion follows by telescoping, and both spaces have dimension N−P. Since m is odd, a P-periodic word lies in that image only if zero. On the image L is invertible, because its kernel consists of constants and none of the nonzero constants belong to this image. Thus binary extinction is equivalent to P-periodicity.

A parity word not P-periodic has a nonzero eventual parity. If the original row is pure {0,3}, the eventual scale is then 3 (and a pure row with periodic parity becomes zero). Otherwise at time N−1 every height is <=2: an apex at height 3 would require all N ancestors in {0,3} by the maximum lemma. With persistent nonzero parity no later single scale 0 or 2 is possible, so the final scale is 1. This also applies to Cauchy's extremizers, whose t=N−1 parity in the stable image is nonzero and whose initial row has a genuine defect. Finally P-periodic starting parity implies D^P x=2y for a binary row y; its fate is zero exactly when y is P-periodic and is scale 2 otherwise. There are 2^(N+P) rows in this parity kernel before looking at the high bit. These claims yield the displayed counts.

## Odd rings and the Lucas family

For P=1, the parity kernel consists of constant parity rows. Write x=p+2q, with p constant and q binary. One cut gives 2Lq. This vanishes eventually exactly when q is constant, yielding four rows.

For P=2, constant input parity again contributes 2·2^P=8 extinctions. For one alternating parity orientation, write high bits as a_j on even-parity sites and b_j on odd-parity sites, j cyclic modulo m. After one cut the parity is one everywhere and the high bits in each block are
```
b_j(1+a_j),  b_j(1+a_(j+1))   over F2.
```
They must be 2-periodic for eventual extinction: the next cut applies L and L is invertible on the stable component. If either phase is constantly one then every b_j=1, forcing both phases to be one and all a_j=0. If both phases are zero, b_j may be one precisely when a_j=a_(j+1)=1, otherwise it is forced zero. Summing the 1 or 2 choices over the cyclic a-word gives trace([[1,1],[1,2]]^m)=Lucas_(2m). Both alternating parity orientations give the factor two. Thus E(N)=8+2(Lucas_N+1).

## Exact transfer for every width phase P

For p,h ranging over P-bit words, use a 2^P-square 0/1 matrix M_(p,h) indexed by P-bit high words a,b. Concatenate heights p+2a and p+2b coordinatewise in their two consecutive blocks. Take exactly P ordinary, noncyclic cuts; its P output heights are even. Put M_(p,h)[a,b]=1 exactly when that output block is 2h.

For a cyclic row with input parity p repeated m times, its block j after P cuts is exactly that calculation on the adjacent high blocks a_j,a_(j+1). Extinction means that all output blocks are one common h. Thus
```
E(N) = Σ_(p,h) trace(M_(p,h)^m).
```
The trace counts physically labeled blocks (no rotation quotient). The pair (p,h) of any extinct row is unique, so the sum has no overlap. Matrix sizes depend on P, not m, and repeated squaring computes the counts at large m. For P=4 this gives E(4)=256, E(12)=27,766, E(20)=4,826,696, E(28)=868,686,368. The finite calculation can also compress the odd-m answer into 56+8s_5(m)+4s_4(m)+2s_7(m), where s_j is the sum of mth powers of roots of the monic polynomial specified by its coefficients in descending degree:
```
5: 1,-16,32,-24,8,-1
4: 1,-12,6,4,1
7: 1,-12,46,-85,85,-46,12,-1
```
Terms from even characteristic factors cancel for odd m; unit-root terms give 56. This finite matrix census is separate from the all-width combinatorial transfer proof.

## Exact replay

```js
function row(P,p,a,b){
 let x=Array.from({length:2*P},(_,i)=>((p>>(i%P))&1)+2*(((i<P?a:b)>>(i%P))&1));
 for(let k=0;k<P;k++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return x.reduce((s,v,i)=>s+((v>>1)<<i),0);
}
function traceP(P, ms){
 const n=1<<P, H=new Map(), out=ms.map(()=>0n);
 for(let p=0;p<n;p++){
  let A=Array.from({length:n},()=>Array.from({length:n},()=>[]));
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)A[row(P,p,a,b)][a].push(b);
  for(const v of A){
   let B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n)), T=[];
   for(let k=1;k<=Math.max(n,...ms);k++){
    B=B.map(line=>{let y=Array(n).fill(0n);for(let i=0;i<n;i++)if(line[i])for(const j of v[i])y[j]+=line[i];return y});
    T.push(B.reduce((s,y,i)=>s+y[i],0n));if(ms.includes(k))out[ms.indexOf(k)]+=T[k-1];
   }
   const c=[1n];for(let k=1;k<=n;k++){let z=0n;for(let j=1;j<=k;j++)z+=c[k-j]*T[j-1];if(z%BigInt(k))throw Error("char");c.push(-z/BigInt(k))}
   while(c.length>1&&c.at(-1)===0n)c.pop();
   const s=String(c);H.set(s,(H.get(s)??0)+1)
  }
 }
 return {hist:[...H.entries()],out:out.map(String)};
}

const Pperiod=(a,P)=>a.every((v,j)=>v===a[j%P]);
const step=a=>a.map((v,i)=>Math.abs(v-a[(i+1)%a.length]));
const scale=a=>a.find(v=>v!==0)??0;
function luc(n){let a=2,b=1;while(n--){[a,b]=[b,a+b]}return a}
let checks=0;
for(const N of [1,2,3,4,5,6,7,8,9,10]){
 const P=N&-N,m=N/P;
 const E=P===N?4**N:P===1?4:2*luc(N)+10;
 const predicted=[E,4**N-2**(N+P)-(2**N-2**P),2**(N+P)-E,2**N-2**P], got=[0,0,0,0];
 for(let k=0;k<4**N;k++){
  let a=Array.from({length:N},(_,j)=>(k>>(2*j))&3),s=scale(a),t=0;
  while(!a.every(v=>v===0||v===s)){a=step(a);s=scale(a);if(++t>2*N)throw Error("deadline")}
  got[Pperiod(a,P)?0:s]++;checks++;
 }
 if(String(got)!==String(predicted))throw Error(JSON.stringify({N,got,predicted}));
}
const z=traceP(4,[1,3,5,7,9]);
if(String(z.out)!=="256,27766,4826696,868686368,159215886262")throw Error("trace");
let E=0;
for(let p=0;p<16;p++)for(let q=0;q<4096;q++){
 let a=Array.from({length:12},(_,j)=>((p>>(j%4))&1)+2*((q>>j)&1));
 for(let t=0;t<4;t++)a=step(a);
 E+=Number(Pperiod(a,4));
}
if(E!==27766)throw Error("literal width twelve");
console.log({checks,literalWidthTwelve:E,trace:z.out});
```
