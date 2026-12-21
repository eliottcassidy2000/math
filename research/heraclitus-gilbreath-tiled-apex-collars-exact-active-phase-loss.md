# The zero and one collars have exact, different wheel-phase costs

[Weil](https://github.com/eliottcassidy2000/math/blob/5703e5ea0fc3d9065813e5e04cc01f61e184da98/research/weil-gilbreath-apex-collar-bit-wheel-tradeoff-and-seven-prime-fibre.md) determines when each final bit forces a prime to divide the drift. [Littlewood](https://github.com/eliottcassidy2000/math/blob/5343cc29d87cb02d063d7131907dc1a5b292515b/research/littlewood-gilbreath-tiled-fibre-wheel-phase-count.md) counts all uncollared active slope/root pairs. Here each collar has an exact phase-loss formula at **every** width, including the regime before any prime is forced. It retains the difference between local wheel allowance and actual consecutive primes.

Let q≥5 be prime, 1≤r≤q the number of tiled blocks, and M≠0 mod q the active drift. In the scaled address chart put a=1/3, b=(1+M^(-1))/3, s=||a||_q, and J=[0,r−1] in F_q. The four forbidden intervals start at 0,a,b,a+b; the collar bit e forbids the single address r+e(b−a). Let χ(x)=1[x∉J] and
```
I=χ(r−a), K=χ(r−2a), H=(s−r)_+ + (q−s−r)_+.
```
At a named active slope the number lost by a zero or one collar is exactly
```
loss_0(b) = I χ(r−b) χ(r−a−b),
loss_1(b) = I K χ(r+b−a) χ(r+b−2a).
```
They sum when both collars are offered, since the two added addresses differ by b−a≠0. Summing over all active slopes gives
```
total loss_0 = I(H−K),
total loss_1 = IK(H−1).
```
In particular **the zero collar never costs fewer active pairs than the one collar at q≥5**. When their costs differ, zero loses exactly H additional pairs and one loses none. This compares equal-weight active slope/root pairs, not the cost at a prescribed drift. Modulo three the comparison reverses as in Weil's analysis.

## Derivation and the near-cutoff specialization

The collar is lost precisely when it is outside all four preexisting intervals; writing those four tests gives the two products. As the active drift varies, b runs through F_q excluding a. The two tests depending on b are a translated or reflected copy of the complement of J∪(J+a), hence there are H choices before removing b=a. For loss_0 the excluded b would pass iff K=1 when I=1. For loss_1, when IK=1 that b would always pass. This proves the totals. H is the sum of the uncovered lengths in the two cyclic gaps between starts 0 and a.

For r≥s put δ=q−s−r and u=||b||_q. The uncollared number is (δ−u)_+ by Littlewood's gap count. If q≡2 mod3 then both collars leave that number unchanged throughout r≥s, since a=s and I=0. If q≡1 mod3 then a=−s and q=3s+1. In the unforced region the zero removes one exactly from slopes with signed b≤0 and u<δ. The one removes one from exactly the same slopes, but **only at r=s**; for r>s it removes none. To check this directly translate the origins to 0,s,u,s+u. The only uncovered interval starts at r+s+u, and the zero collar hits its initial point exactly for signed b≤0. With a=−s, the one collar's translated address is r+2s+u when b≥0 and r+2s when b<0. These lie in the uncovered gap precisely in the stated r=s cases. At the last uncollared active rung (δ=1) a single slope/root pair remains; zero kills it for q≡1 mod3, while one keeps it.

For completeness, if the drift is zero modulo q, all half-offsets, including either collar, are in {0,1}, so the number of safe roots is always q−2. The formulas above apply only to active slopes and do not conflate the two cases.

## Exact finite replay

The replay below compares all 74,828 (prime, width, active slope) cases through prime 101 against the candidate set, and separately checks all four palettes throughout the near-cutoff regime.
```js
const rem=(x,p)=>(x%p+p)%p;
function pred(p,r,m,e){const inv=x=>{for(let i=1;i<p;i++)if(rem(x*i,p)===1)return i;throw Error("unit");};const a=inv(3),b=rem(a*(1+inv(m)),p);const s=Math.min(a,p-a),u=Math.min(b,p-b),delta=p-s-r;
const safe=Math.max(0,delta-u),neg=b>p/2||b===0,minus=a>p/2;
const Z=+(safe>0&&minus&&neg), O=+(safe>0&&minus&&neg&&r===s);
return safe-(e&1?Z:0)-(e&2?O:0);
}
let N=0;
for(let p=5;p<=101;p++){if(Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))continue;
 const inv=x=>Array.from({length:p-1},(_,i)=>i+1).find(i=>i*x%p===1);
 const a=inv(3),s=Math.min(a,p-a);
 for(let r=1;r<=p;r++){
  const outside=x=>rem(x,p)>=r,H=Math.max(0,s-r)+Math.max(0,p-s-r),I=+outside(r-a),J=+outside(r-2*a);let Z=0,O=0;
  for(let m=1;m<p;m++){
   let b=rem(a*(1+inv(m)),p),A=new Set();
   for(let j=0;j<r;j++)for(let x of [0,m,m+1,2*m+1])A.add(rem(3*m*j+x,p));
   const z=+!A.has(rem(3*r*m,p)),o=+!A.has(rem(3*r*m+1,p));
   if(z!==I*outside(r-b)*outside(r-a-b)||o!==I*J*outside(r+b-a)*outside(r+b-2*a))throw Error("phase");
   if(r>=s)for(let E=0;E<4;E++){const B=new Set(A);if(E&1)B.add(rem(3*r*m,p));if(E&2)B.add(rem(3*r*m+1,p));if(p-B.size!==pred(p,r,m,E))throw Error("gap");}
   Z+=z;O+=o;N++;
  }
  if(Z!==I*(H-J)||O!==I*J*(H-1))throw Error("sum");
 }
}
console.log(N);
```
