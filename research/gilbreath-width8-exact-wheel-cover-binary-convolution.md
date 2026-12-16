# A binary convolution closes the width-eight minimum at 6257 and 15377

This closes both primes left by the [coset and prime-field moment screens](https://github.com/eliottcassidy2000/math/blob/47a1104f1348f03c89781e63d55e98b84cc06291/research/gilbreath-width-eight-balanced-prefix-ratio-asymptotic.md). For the [fixed width-eight prefix model with independently chosen full continuations](https://github.com/eliottcassidy2000/math/blob/84f8d114bb9ea179fcd29bcec6ec5e2f78530d6b/research/littlewood-gilbreath-full-wheel-minimum-all-prefix-ratios.md), the exact number of branches is **781** at 6257 and **1921** at 15377. This is a synthetic wheel statement, not a statement about consecutive prime gaps.

## Exact gluing criterion

Write p−1=8m, D={1,…,8}, and choose a primitive root g of F_p. Use multiplicative logs as indices in the binary ring R=F_2[X]/(X^(8m)−1). Put F=Σ_{j in D} X^log_g(j). At the counting bound m−2, all 17 prefix points and all 8(m−2) continuation slots must be distinct, covering F_p without overlaps. The seam itself supplies zero. The remaining 16 prefix points have logs L. Let Y be the binary indicator of the required nonzero positions (the complement of L).

For a bank whose multiplier indicator is B, the condition is exactly

    F B = Y in R,   wt(B) = m−2.

Necessity follows by taking intersection multiplicities modulo two. For sufficiency all the target positions have odd, hence at least one, hit. There are exactly 8(m−2) hits available, equal to the size of the target; therefore every target is hit exactly once and every other position is missed. This is the information the prime-field power-sum test does not recover: the section must have small **Boolean support**, not just the right spectral vanishing.

For G=gcd(F,X^(8m)−1), solvability without the weight condition is equivalent to G|Y. A Bézout coefficient for F gives a particular solution reduced modulo h=(X^(8m)−1)/G, and all solutions are B_0+hQ with deg Q<deg G.

At the six benchmark primes below the exact gcd is G=1+X+…+X^7=(X+1)^7. Hence h=(X+1)·(1+X^8+…+X^(8(m−1))). The kernel is exactly the even-parity subsets of the eight log classes, repeated in all m blocks. Coset balance ensures divisibility of Y by G (each class has m−2 entries), so the linear test alone excludes nothing here either. But if w_j counts selected positions in class j of a particular binary solution, switching class j changes that contribution from w_j to m−w_j. Thus eight counters and one parity rule compute the exact minimum binary support.

| p | Counting bound | Balanced ratios | Minimum binary support across those ratios |
|---|---:|---:|---:|
| 3617 | 450 | 9 | 1704 |
| 5417 | 675 | 18 | 2585 |
| 6257 | 780 | 10 | 2996 |
| 7433 | 927 | 21 | 3557 |
| 15377 | 1920 | 40 | 7476 |
| 17657 | 2205 | 46 | 8591 |

The upper bound m−1 is explicit: at ratio C/K=6, the final prefix block already supplies −11D; omit −11D from the partition by the multipliers −11H, where H is the subgroup of order m. The cited construction realizes it with both first hits and collapses the other competing wheels by rescaling. K=0 cannot realize the counting bound (all full continuations coincide modulo p and the combined trace has at most 25 positions).

This is the binary-seam principle from the [matrix/tournament archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/binary-seam-syndrome-decoder.md) with a different last step: the syndrome gives an affine family, and the available mass forces the exact lift. No real prime tape is constructed.

## Exact replay (JavaScript)

```js
function scan(p){
 const n=p-1,m=n/8;let L;
 for(let g=2;g<p;g++){let l=new Int32Array(p).fill(-1),a=1,i=0;while(l[a]<0){l[a]=i++;a=a*g%p;}if(i===n){L=l;break;}}
 const bit=i=>1n<<BigInt(i),deg=x=>x.toString(2).length-1,P=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
 function div(a,b){let q=0n,db=deg(b);while(a&&deg(a)>=db){let d=deg(a)-db;q^=bit(d);a^=b<<BigInt(d);}return [q,a];}
 function mul(a,b){let r=0n;if(deg(a)<deg(b))[a,b]=[b,a];while(b){let z=b&-b;r^=a<<BigInt(deg(z));b^=z;}return r;}
 let f=0n;for(let j=1;j<=8;j++)f^=bit(L[j]);
 const FIXF=f;
 let H=bit(n)|1n,a=H,b=f,s=0n,t=1n;
 while(b){let [q,r]=div(a,b);[a,b]=[b,r];[s,t]=[t,s^mul(q,t)];}
 if(a!==255n)throw Error('kernel '+p+' '+deg(a));
 const h=div(H,a)[0],all=bit(n)-1n,s0=div(s,h)[1];
 if(new Set(Array.from({length:8},(_,i)=>L[i+1]%8)).size!==8)throw Error('not a tiling prime');
 const v=[44,43,43,42,42,41,41,40,40,35,30,25,20,15,10,5];
 let trials=0,best=n,which=[];
 for(let c=0;c<p;c++){
   let z=v.map((b,i)=>((16-i)*c+b)%p);
   if(z.includes(0)||new Set(z).size<16||new Set(z.slice(0,8).map(x=>L[x]%8)).size<8)continue;
   trials++;
   let y=all;for(const x of z)y^=bit(L[x]);
   let [Y,R]=div(y,a);if(R)throw Error('coset balance should suffice here');
   let B=div(mul(Y,s0),h)[1];
   if(div(mul(FIXF,B)^y,H)[1])throw Error('forward replay');
   let w=Array(8).fill(0),i=0;
   // Hex is big-endian; track the log index of each nibble from the right.
   for(const c of B.toString(16).split('').reverse()){const v=parseInt(c,16);for(let j=0;j<4;j++)w[(i+j)%8]+=(v>>j)&1;i+=4;}
   let min=n;
   for(let mask=0;mask<256;mask++){
     if((P[mask>>4]+P[mask&15])%2)continue;
     const W=w.reduce((s,u,j)=>s+((mask>>j)&1?m-u:u),0);
     min=Math.min(min,W);
   }
   if(min<best){best=min;which=[c];}else if(min===best)which.push(c);
 }
 return [p,m-2,trials,best,which];
}
const expected=[[3617,450,9,1704,[3056]],[5417,675,18,2585,[231]],[6257,780,10,2996,[3893]],[7433,927,21,3557,[133]],[15377,1920,40,7476,[14411]],[17657,2205,46,8591,[9363]]];
for(const row of expected)if(JSON.stringify(scan(row[0]))!==JSON.stringify(row))throw Error(row);
```
