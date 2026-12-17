# Three primes really are needed in some phase joins, but only 56 states suffice

Extend the [13/29 same-exponent obstruction](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md) through prime 97, using the [named prefix-repair atlas through length 83](https://github.com/eliottcassidy2000/math/blob/14ac075bf909a893916934c66deb4dbec6a44ff1/research/collatz-shared-prefix-square-repairs-through-83-sharp-banks.md). Keep the same integral Pell start and stride in every prime calculation. Each prime reports the phases of the **same exponent** at which both sources are square. Among rows with locally nonempty reports, count minimal incompatible subsets of prime checks (a row and a subset count separately).

| Maximum repair length | Marked rows | Minimal incompatible pairs | Minimal incompatible triples | Larger minimal sets |
|---:|---:|---:|---:|---:|
| 82 | 1730 | 889 | 61 | 0 |
| 83 | 3406 | 1931 | 143 | 0 |

The first three-prime obstruction has largest prime 41. On original cylinder 1525968851543, repaired address 37112090448149 modulo 68630377364883, at repair cap 80: all three clocks have period seven, and
     
    prime 13: {3,4,5}
    prime 29: {4,6}
    prime 41: {3,6}.
     
The pair overlaps are 4, 3, and 6; there is no common phase. Thus even comparing every pair of prime reports cannot recover the full obstruction. Among the 143 triples, 128 already contradict on the shared mod-7 projection and 15 on shared mod 4; none of the witnessed triples needs a higher precision to certify its incompatibility. This does not shrink the minimum bank excluding the *entire* atlas at cap 31, where no triple obstruction occurs.

## Exact shared-coordinate reduction

For 5/13 the only shared nontrivial prime-power clock is period 11 at primes 23 and 67. The other nontrivial periods 31 and 41 occur once each, coprime to that pair and to each other. The global check is therefore an 11-phase intersection after discarding singleton vetoes.

For 12/13, keep one exponent modulo **56=8·7**. For each local clock n except those of period 22, project its allowed set onto gcd(n,56). Every discarded prime-power coordinate is private to that report: in particular the extra factor 7 at period 49 occurs only at prime 97, and the factor 13 in period 52 occurs at just one place. By CRT an exponent on the shared clock extends to each of these private coordinates independently. The two period-22 places, 43 and 67, share an extra 11-coordinate. If both are present intersect their sets **before** projecting to parity, then use that parity constraint on the 56-state clock. If only one is present it can project to parity directly. This is exact for **any subset** through 97, not a heuristic bound from pairwise overlap.

## Replay

In the linked 82-replay replace the prime list by primes 7 through 97, keep its returned RAW rows, and replace `menus(W,true,82)` by `menus(W,true,83)` for the extended count. The six raw word starts and same-mark digit lift are unchanged. Append this check to the resulting array R. Locally empty reports are omitted here because their singleton obstructions are already known; globally unrestricted reports are also omitted except where they could participate in the shared period-22 join.

```js

function phaseCores(R){
 const U=(1n<<56n)-1n,gcd=(a,b)=>b?gcd(b,a%b):a;
 function mask(B,d){let s=0n,D=new Set(B.map(x=>x%d));for(let h=0;h<56;h++)if(D.has(h%d))s|=1n<<BigInt(h);return s;}
 const counts={},per={},min={},example={},shadow={};
 for(const r of R){
  if(r.kind===5){
   const q=r.phases.filter(z=>z.n===11);
   if(q.length!==2||r.phases.some(z=>![1,11,31,41].includes(z.n)))throw Error("5/13 periods");
   if(q.every(z=>z.B.length)&&!q[0].B.some(i=>q[1].B.includes(i))){counts[2]=(counts[2]??0)+1;per["23,67"]=(per["23,67"]??0)+1;}
   continue;
  }
  const P=r.phases.filter(z=>z.B.length&&z.B.length!==z.n).map(z=>({...z,mask:mask(z.B,gcd(z.n,56))})).filter(z=>z.n===22||z.mask!==U);
  if(r.phases.some(z=>![1,2,4,7,8,14,22,29,49,52,62,74].includes(z.n)))throw Error("12/13 periods");
  const J=P.map((z,i)=>[z,i]).filter(([z])=>z.n===22), M=J.length===2 ? (1<<J[0][1])|(1<<J[1][1]):0;
  const joint=J.length===2?mask(J[0][0].B.filter(i=>J[1][0].B.includes(i)),2):U;
  const bad=[];
  for(let s=1;s<(1<<P.length);s++){
    if(!(s&(s-1))||bad.some(b=>(s&b)===b))continue;
    let x=M&&(s&M)===M?joint:U;for(let i=0;i<P.length&&x;i++)if(s>>i&1)x&=P[i].mask;
    if(x)continue;bad.push(s);
    const Q=P.filter((_,i)=>s>>i&1),k=Q.length,key=Q.map(z=>z.p).join(","),cap=Q.at(-1).p;
    counts[k]=(counts[k]??0)+1;per[key]=(per[key]??0)+1;
    if(k>2){
     const d=Q.reduce((g,r)=>gcd(g,r.n),0), same=Q.map(z=>mask(z.B,d)).reduce((x,y)=>x&y,U);
     const K=d+":"+Number(!!same);shadow[K]=(shadow[K]??0)+1;
     if(!(k in min)||cap<min[k]){min[k]=cap;example[k]=[r.Q,r.v,r.M,r.cap,r.offset,Q.map(({p,n,B})=>[p,n,B])];}
    }
  }
 }
 return {counts,per,min,example,shadow};
}

const z=phaseCores(R), exp=R.length===1730?{"2":889,"3":61}:{"2":1931,"3":143};
if((R.length!==1730&&R.length!==3406)||JSON.stringify(z.counts)!==JSON.stringify(exp)||
   z.min[3]!==41||z.shadow["4:0"]!==(R.length===1730?7:15)||
   z.shadow["7:0"]!==(R.length===1730?54:128))throw Error("phase cores");
```

The archive distinction is the same as in the [prime-layer gluing cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), the [Pell marked rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), and the [folded square-sum clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a): private coordinates can be erased only after identifying the shared clock. The bound is for these named affine/Pell repairs, not for arbitrary words or Collatz descent.
