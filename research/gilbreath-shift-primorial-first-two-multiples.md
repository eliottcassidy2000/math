# Two multiples suffice for the shifted Gilbreath prime-packet wheel

For the half-offsets (t_j+ja), with (t=(0,0,2,9,17,17,35,35,\ldots)), prescribe the first (L) endpoints. Put (P_L=\prod_{3\le p\le L-6}p), over odd primes. **For every (L\ge11), the least locally admissible positive shift is either (P_L) or (2P_L).** The factor two is necessary already at (L=11,12,16). This sharpens the [six-position fringe and factor-13 bound](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md) and the [independent primorial fence](https://github.com/eliottcassidy2000/math/blob/0127d2be5676fbf7e46b5a8294654f8bafe974a5/research/gilbreath-shift-packet-primorial-fence-all-lengths.md).

## Why only one large prime needs checking

If (p\le L-6) is odd and does not divide (a), the constant-offset tail makes a full circuit modulo (p). Conversely, for (p\mid a) the five offsets (0,2,9,17,35) do not fill any odd prime (check 3 and 5). The physical offsets are even, so 2 passes. Primes above (L) cannot be filled. Thus only the fringe (L-5\le p\le L) remains after setting (a=kP_L).

For a fringe prime not dividing (a), index residues in the tail's step (a), with zero at position 6. The still missing positions are exactly the last (p+6-L) positions on this cycle, i.e. (-1,-2,\ldots,-(p+6-L)). Put (C=(35,35,33,26,18,18)). Head index (i) fills position (-s) iff
[
(i-6+s)a=C_i\pmod p.
]
In particular (-1) is filled iff (4a$ belongs to (B=\{-28,-35,-44,-52,-72\}) modulo (p), for (p>109). Index 5 contributes no solution.

If both (-1,-2) are filled, by indices (i,j) respectively, then (C_i(j-4)-C_j(i-5)=0\pmod p). Excluding impossible indices (i=5,j=4) and equal indices (a single head cannot fill two different positions), the absolute determinants are
[
0,3,6,8,14,19,27,34,36,37,45,62,69,70,87,95,107,125.
]
None of the nonzero entries has a prime factor above 109. The sole zero is ((i,j)=(1,0)), and gives (4a=-35\pmod p). For this shift, position (-3) would require one of (35,70,97,104,107,142) to vanish modulo (p), obtained by substituting into ((i-3)a=C_i) and multiplying by two after clearing denominators. None has a prime factor above 109. Hence at (p>109) the exact fringe is:
- (p\ge L-3): no obstruction;
- (p=L-4): the sole forbidden shift is (4a=-35\pmod p);
- (p=L-5): the five forbidden shifts are (4a\in B\pmod p).

For (L\ge115), all fringe primes exceed 109. At most one of (L-4,L-5) is prime, since they are consecutive. At (p=L-4) one forbidden residue cannot exclude both (P_L) and (2P_L). At (p=L-5), excluding both would give (2b=b'\pmod p) for (b,b'\in B). No such equality holds over the integers, and the nonzero differences have prime factors only in (\{2,3,5,7,11,13,19,23,29,53,109\}). Thus either (P_L) or (2P_L) passes all primes simultaneously. In particular if neither of the two slots is prime then (P_L) is automatically exact; when one is prime, test the listed congruence at (a=P_L) once. This is a test on the shift, not a bound for the starting prime.

## Finite seam and replay

For (11\le L\le114) the direct residue check below shows that the doubled shift is needed only at (L=11,12,16,21,22,42,58,88). It also checks the determinant and multiplier lists used above.

```js
const T=[0,0,2,9,17,17], C=T.map(t=>35-t), B=[-28,-35,-44,-52,-72];
const ps=[];
for(let p=2;p<=142;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const uniq=x=>[...new Set(x)].sort((a,b)=>a-b);
const det=[];
for(let i=0;i<5;i++)for(let j=0;j<6;j++)if(j!==4&&i!==j){
 const d=C[i]*(j-4)-C[j]*(i-5);
 if(!d&&(i!==1||j!==0))throw Error("extra zero");
 det.push(Math.abs(d));
}
if(uniq(det).join()!=="0,3,6,8,14,19,27,34,36,37,45,62,69,70,87,95,107,125")throw Error("det");
if(T.map((t,i)=>35*(i-3)+4*(35-t)).join()!=="35,70,97,104,107,142")throw Error("third");
const dif=B.flatMap(b=>B.map(c=>2*b-c));
if(dif.includes(0)||ps.filter(p=>dif.some(d=>d%p===0)).join()!=="2,3,5,7,11,13,19,23,29,53,109")throw Error("pairs");
const two=[];
for(let L=11;L<=114;L++){
 const odd=ps.filter(p=>p>2&&p<=L);
 const P=odd.filter(p=>p<=L-6).reduce((m,p)=>m*BigInt(p),1n);
 const ok=k=>odd.every(p=>{
  const a=Number(BigInt(k)*P%BigInt(p));
  return new Set(Array.from({length:L},(_,j)=>((T[j]??35)+j*a)%p)).size<p;
 });
 if(!ok(1)){if(!ok(2))throw Error(L);two.push(L)}
}
if(two.join()!=="11,12,16,21,22,42,58,88")throw Error("finite seam");
```

The [three certified shift-15 packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) settle an actual prime realization at one shift and length. The result here only supplies admissibility, including shift 30 for both 11 and 12 endpoints. It does not certify those prime realizations or prove Gilbreath's conjecture.
