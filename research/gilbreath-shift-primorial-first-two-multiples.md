# The shifted prime-packet wheel: exact primorial law and head-order census

Prescribe the first $L$ half-offsets $t_j+ja$, with $t=(0,0,2,9,17,17,35,35,\ldots)$. Write $P_L$ for the product of the odd primes at most $L-6$. For every $L\ge11$, the least locally admissible positive shift is $P_L$ or $2P_L$. Beyond $L=114$, at most one prime tests which one. The same multiset of head marks can have a different obstruction: **one adjacent swap removes every two-hole obstruction at primes greater than 350**, and 96 of the 180 distinct orders have no such obstruction.

## The primorial law for the original order

If an odd prime $p\le L-6$ does not divide $a$, the arithmetic tail alone covers every residue modulo $p$. If $p$ divides $a$, the five values $0,2,9,17,35$ do not fill any odd prime (check 3 and 5). The physical offsets are all even, and primes above $L$ have too many residues. Hence after taking $a=kP_L$ only primes at positions $L-5,\ldots,L$ remain. This is the [primorial fringe](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md).

For a fringe prime not dividing $a$, use the tail's step $a$ as the residue unit, with zero at position 6. Its missing residues are $-1,-2,\ldots,-(p+6-L)$. Set $C=(35,35,33,26,18,18)$. Head index $i$ fills hole $-s$ exactly when $(i-6+s)a=C_i\bmod p$.

For $p>109$, filling $-1$ means $4a\in B=\{-28,-35,-44,-52,-72\}\bmod p$. Filling both $-1$ and $-2$ entails $C_i(j-4)-C_j(i-5)=0\bmod p$. Exclude the zero denominators and the same-index choices. The absolute determinants are $0,3,6,8,14,19,27,34,36,37,45,62,69,70,87,95,107,125$. The only zero comes from $(i,j)=(1,0)$ and means $4a=-35\bmod p$. None of the nonzero determinants can vanish at $p>109$. Substituting $4a=-35$ into the test for hole $-3$ gives the six possible numerators $35,70,97,104,107,142$, none zero modulo such $p$. Therefore:
- $p\ge L-3$: no obstruction;
- $p=L-4$: exactly one forbidden shift, $4a=-35\bmod p$;
- $p=L-5$: exactly five forbidden shifts, $4a\in B\bmod p$.

For $L\ge115$ this covers all fringe primes. At most one of $L-4,L-5$ is prime. A single forbidden residue cannot reject both $P_L$ and $2P_L$. Nor can the five-element set reject both, since it would require $2b=b'\bmod p$ with $b,b'\in B$ and all the nonzero differences $2b-b'$ have prime factors at most 109. This proves the bound above the finite seam.

The literal replay checks $11\le L\le114$. Doubling is needed at $L=11,12,16,21,22,42,58,88$ and nowhere else in this range.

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

## Which part is due to the order of the six marks?

Independently compare the [rational fringe result](https://github.com/eliottcassidy2000/math/blob/290481a678bba6622e05055c747b7cb20fe7ccd0/research/gilbreath-constant-tail-all-length-primorial-shift-law.md) and [inverse clock](https://github.com/eliottcassidy2000/math/blob/457f3ed5c38614ac319d8d5c4cd9f5c664c04c25/research/gilbreath-local-primorial-law-all-prefix-lengths.md). The new order test below keeps the entire multiset of head values and the entire tail, changing only the labels of the head slots.

For a permutation of the head put $R_s=\{C_i/(i-6+s):i-6+s\ne0\}$ over the rationals. For every prime $p>350$, exact intersections of these rational sets give the modular intersections at holes $-1,-2,-3$: a nonzero cross-product has absolute value at most $2\cdot35\cdot5=350$. No nonzero rational in a set becomes zero modulo such $p$. The counts over the 180 named head orders are:

|Distinct shifts filling hole 1|Filling holes 1 and 2|Filling holes 1, 2 and 3|Orders|
|---:|---:|---:|---:|
|5|0|0|96|
|5|1|0|72|
|5|2|0|12|

Swapping **only** head slots 1 and 2 (zero-indexed) takes the original from the middle class to the first, and it is the only adjacent transposition of the original order that does so. The new head is $(0,2,0,9,17,17)$. At every $p>350$ this removes the entire $p+4$ cutoff; all that remains is $p+5$ at the five one-hole residues, or $p+6$. No unordered head summary could detect the difference. The census shows that no reordering produces an obstruction at $p+3$ for these primes.

If $p>350$ is the first odd prime not dividing the shift then these are also global first-failure times: smaller odd primes divide the shift and pass, and a larger prime $q$ is at least $p+2$, so its first possible failure is $q+4\ge p+6$. The changed head is an experiment on the shifted-offset family, not a claim about the original recurrence or about prime realizations. In particular the reorder is not a way of changing the already certified packets.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function hole(c,s){return new Set(c.flatMap((x,i)=>{
 const k=i-6+s;
 if(!k)return [];
 const d=gcd(x,Math.abs(k));
 return [(k<0?-1:1)*x/d+"/"+Math.abs(k)/d];
}))}
const stock=[35,35,33,26,18,18], counts={};
const both=c=>{const r=hole(c,2);return [...hole(c,1)].filter(x=>r.has(x))};
function perm(head,tail){
 if(!tail.length){
  const r=hole(head,3), z=both(head);
  const k=[hole(head,1).size,z.length,z.filter(x=>r.has(x)).length].join();
  counts[k]=(counts[k]??0)+1;return;
 }
 for(let i=0;i<tail.length;i++) if(!i||tail[i]!==tail[i-1])
   perm([...head,tail[i]],tail.filter((_,j)=>j!==i));
}
perm([],stock);
if(Object.keys(counts).length!==3||
 counts["5,0,0"]!==96||counts["5,1,0"]!==72||counts["5,2,0"]!==12)
 throw Error("head census");
const eliminated=[];
for(let j=0;j<5;j++){
 const c=stock.slice();[c[j],c[j+1]]=[c[j+1],c[j]];
 if(!both(c).length)eliminated.push(j);
}
if(eliminated.join()!=="1")throw Error("adjacent test");
```
