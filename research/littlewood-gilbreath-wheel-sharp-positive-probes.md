# Exact three-probe chamber for capped consecutive-prime seeds

The [fixed-sign Pascal chamber](https://github.com/eliottcassidy2000/math/blob/358e13fb235bdda0ea19cdd422206cab4d5f5a98/research/gilbreath-optimal-fixed-linear-probe-magnitudes.md) and its [positive-seed refinement](https://github.com/eliottcassidy2000/math/blob/592c834232ac576dcfb1844008c7c9c688f62b10/research/gilbreath-positive-seed-and-congruence-optimal-unimodular-probes.md) compute the optimal probes once one has the appropriate support function. The repeated-unit-gap maximizers for the positive box need not be consecutive-prime tapes. The [two-gap wheel](https://github.com/eliottcassidy2000/math/blob/1a593340bf67affac0a4b5084cb70e93b3387538/research/littlewood-gilbreath-exact-two-gap-wheel-all-caps.md) makes the correct support exact at depth three.

## All cap sizes at depth three

Let the three initial half-gaps (u,v,w) lie in [1,H], H>=3, and originate at a prime greater than 3. The right diagonal is
```
d0=w, d1=abs(w-v), d2=abs(d1-abs(v-u)).
```
For the three common fixed probes the chamber lower bounds in transformed coordinates are b0=max(d0+d1+d2), b1=max(-2d0-d1), and b2=max(d0). Convolution inversion gives x=(b0, 3b0+b1, 6b0+3b1+b2).

Modulo 3 two consecutive raw 1s cannot both occur; if H=1 mod 3, the same holds for either ordering of (1,H), or for two raw 2s. More exactly set c=5 when H=1 mod 3 and c=3 otherwise. Then
```
b = (3H-c, -3, H)
x = (3H-c, 9H-3c-3, 19H-6c-9).
```

To prove b0, first assume H is not 1 mod 3. If w<H, use d1,d2<=H-1. If w=H and d1<=H-2 use d2<=H-1. If w=H and d1=H-1 then v=1 and u differs from 1. This forces d2<=H-2. The upper bound 3H-3 is attained by (2,1,H): its nonzero half-gap steps mod 3 alternate, with H possibly a neutral step. For H=1 mod 3 all adjacent gaps differ by <=H-2, since distance H-1 requires the prohibited pair (1,H). If w<H, the bound 3H-5 follows immediately. If w=H and d1=H-2 then v=2; two 2s are prohibited, so d2<=H-3. The word (1,2,H) attains 3H-5. For b1, if w=1 then v!=1 so 2w+d1>=3, with equality at (1,2,1); if w>=2 the bound is automatic. For b2, w=H is already attained by the word for b0.

All three support witnesses have four prime positions in their offset sets, so primes >=5 cannot obstruct admissibility, and the indicated mod-3 phase proves sharpness for every primorial-wheel language containing 3, whether or not the words have been located on the actual prime tape. For real consecutive primes the formula remains an upper bound on the least common probe bank, and becomes a genuine optimum whenever its support extrema are witnessed on real tapes. In the first million gaps the three support extrema all occur for 55 of the 75 caps 3 through 77, including every cap from 3 through 50. This is a finite observation, with no claim about missing witnesses at larger heights.

In particular at cap 7, the start 107 gives gaps (1,2,7) from primes (107,109,113,127) and start 5 gives (1,2,1) from (5,7,11,13). Those actual witnesses prove that **(16,45,94)** is exactly least in this chamber for the genuine prime-seed family beyond 3, not just a smaller wheel bound. The strict bank is (17,49,104). The old generic positive bank was (19,55,115). This optimizes artificial common probes, not a claim that the probes occur as consecutive prime gaps.

## Cap 7 at greater depths

An exact enumeration of the mod-30 language (and independently mod 210 and mod 2310) gives the following chamber support vectors. Every coordinate is attained on the true million-gap panel, so the least bank over the actual prime-seed family matches the wheel optimum through depth eight. The attaining word may depend on the coordinate.

| Depth | Support vector b | Componentwise least probes |
| ---: | --- | --- |
| 3 | 16, -3, 7 | 16, 45, 94 |
| 4 | 20, -5, 26, -1 | 20, 75, 206, 453 |
| 5 | 24, -7, 61, -5, 7 | 24, 113, 386, 1035, 2332 |
| 6 | 28, -9, 116, -14, 40, -1 | 28, 159, 650, 2061, 5416, 12363 |
| 7 | 32, -11, 195, -30, 134, -7, 7 | 32, 213, 1014, 3715, 11180, 28945, 66626 |
| 8 | 36, -13, 302, -55, 344, -27, 54, -1 | 36, 275, 1494, 6213, 21096, 61207, 156762, 363017 |

For reproducible lower-bound witnesses, at each depth the following list gives the starting prime of one actual window for each successive support coordinate:
- 3: 107, 5, 107.
- 4: 103, 7, 103, 7.
- 5: 101, 5, 101, 5, 101.
- 6: 97, 1847, 97, 19, 97, 11.
- 7: 900563, 47111, 89, 79, 89, 17, 89.
- 8: 3058873, 348421, 83, 11783, 83, 13, 83, 5.

The verifier only needs consecutive primes at the listed supports, not the entire million-gap scan. The full depth-three census instead iterates every triple, places its three supports in the bucket indexed by its largest raw gap, and takes prefix maxima over those buckets. At higher depth the wheel recursion keeps the set of possible terminal residues after each appended gap: rotate by twice that gap modulo W, intersect the units, and stop if empty. The right-edge update uses differences against the previous right diagonal. This preserves the same candidate word when pricing every support coordinate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const choose=(n,k)=>k<0||k>n?0:Array.from({length:k},(_,i)=>(n-i)/(i+1)).reduce((a,b)=>a*b,1);
function probes(W,H,maxh){
 const all=(1n<<BigInt(W))-1n, unit=Array.from({length:W},(_,i)=>gcd(i,W)===1).reduce((s,v,i)=>s|(v?1n<<BigInt(i):0n),0n);
 const shifts=Array.from({length:H},(_,i)=>BigInt((2*i+2)%W));
 const C=Array.from({length:maxh+1},(_,h)=>Array.from({length:h},(_,k)=>Int32Array.from({length:h},(_,i)=>Math.round(choose(h-1-i,k))*(k%2?-1:1))));
 const ans=Array.from({length:maxh+1},(_,h)=>({h,count:0,b:Array(h).fill(-Infinity),w:Array(h).fill(null)}));
 const stack=Array.from({length:maxh+1},(_,i)=>new Uint8Array(i)),word=new Uint8Array(maxh);
 function visit(h,mask){
  if(h){const a=ans[h],d=stack[h];a.count++;
   for(let k=0;k<h;k++){const c=C[h][k];let z=0;for(let i=0;i<h-k;i++)z+=d[i]*c[i];if(z>a.b[k]){a.b[k]=z;a.w[k]=[...word.slice(0,h)];}}
  }
  if(h===maxh)return;
  const d=stack[h],e=stack[h+1];for(let x=1;x<=H;x++){const s=shifts[x-1],y=((mask<<s)|(mask>>(BigInt(W)-s)))&all&unit;if(!y)continue;
   e[0]=word[h]=x;for(let i=0;i<h;i++)e[i+1]=Math.abs(e[i]-d[i]);visit(h+1,y);
  }
 }
 visit(0,unit);
 for(const a of ans.slice(1)){const h=a.h;a.probes=a.b.map((_,k)=>a.b.slice(0,k+1).reduce((s,v,j)=>s+Math.round(choose(h+k-j-1,k-j))*v,0));}
 return ans.slice(1);
}
console.log(probes(30,7,8).slice(2).map(x=>[x.h,x.count,x.b,x.probes]));
```

This calculation improves the top of the formal observer, not the size cap or its occurrence on the infinite prime tape. It uses the same unimodular inverse for signed congruence rounding if one common modulus is prescribed.
