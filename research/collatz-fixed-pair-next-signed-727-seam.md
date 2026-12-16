# The next signed Collatz table comparison has modulus 727

On the fixed Pell family that realizes the two length-32 joins, keep the first table of the [47 comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/fe4537fd68d2a7b6a1e39a8082b84fafca08cf4f/concepts/guarded-computation/collatz-least-fixed-pair-signed-47-seams-and-covering-rungs.md), but move the later table forward one complete 110 block. This gives a separate 727 seam. It can coexist with the 47 seam, even on opposite signed rails at the same starting window. Neither is an orbit meeting or another square join.

Let Z_i=9B(9/8)^i/64 and let s=±1. As in the 47 comparison, the first table at time 3i+2 has size M=64Z_i−39s. At time 3i+6+3h the later table has size N_h=36(9/8)^h Z_i−19s, since a full block multiplies the shifted height by 9/8. These formulas require i+h+2≤k. Thus
```
9^(h+1) M − 16·8^h N_h = −s(351·9^h − 304·8^h).
```
The first moduli of this resultant are 47, 727 and 8975. At h=1, gcd(M,N_1)=727 exactly when Z_i≡±171 mod 727, with the sign of the rail; otherwise it is 1. Indeed 727 is prime and the two scalar coefficients are units there. The factor 9/8 has order 121 mod 727, whereas the Pell unit has order 728 on the marked seed. The two seam targets belong to different cosets of the block subgroup, since −1 is not in its odd-order subgroup.

## Exact phase census and first seeds

Across the 728 Pell phases, 108 have a plus seam, 114 a minus seam, 502 have a nonzero seed residue in neither target coset, and four have zero seed residue. This contrasts with the 47 comparison, where there is no permanently invisible phase. Exact seeds above rung six lie in exponents 0 or 5 mod 8, the two residues of the old dyadic classes. In the 0 branch, 18 of its 91 Pell phases give plus and 15 minus. In the 5 branch the counts are 14 plus and 12 minus. Thus even arbitrarily long ascents do not force this longer seam for every phase.

Using the old exponent parameter and all windows, the first actual seeds in each sign are already at rung seven:

| rail | least exponent e in seed-height order | window i | shortcut times |
|---|---:|---:|---|
| minus | −33390236993168363 | 3 | 11 and 18 |
| plus | −52755503998149611 | 4 | 14 and 21 |

At the first minus seed, a **plus 47** seam also starts at window 3 and compares times 11 and 15. Thus the two signs can coexist on the same seed if the choice of later table changes. This does not contradict the impossibility of getting both signs for the *same* 47 test. The least plus 727 witness stated here uses all windows, not the optional square-stencil parity restriction.

The minimum proof uses the eight old CRT classes with modulus 967004684156928; the shifts from −60 to 60 contain all exponents of absolute size at most the displayed maxima. Exact dyadic tests then select the actual rung. Strict increase of seed height with |e| is from the bound in the linked 47 proof. Fixing one exact rung and residue mod 8, adding a multiple of (P−1) times a sufficiently large power of two preserves the rung and ranges through the relevant 91 phases modulo 728, because its gcd with 728 is exactly 8. The same step has gcd 1 with 23, so the 47 phase is independently selectable there.

## Replay

```js
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
const F=[23573n,64920n,89109n,130456n];
const P=14755320499n,J=3n**20n,K=92064214136n,A=P-1n,T=131072n,N=A*T/2n,M=2n**100n;
const abs=x=>x<0n?-x:x,m=(x,p)=>(x%p+p)%p;
function clock(e,p){
 let a=1n,b=1n,c=5n,d=e<0n?-2n:2n;
 for(e=abs(e);e;e>>=1n){
  if(e&1n)[a,b]=[m(a*c+6n*b*d,p),m(a*d+b*c,p)];
  [c,d]=[m(c*c+6n*d*d,p),m(2n*c*d,p)];
 }return [a,b];
}

function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function row(p){
 const inv=a=>pow(m(a,p),p-2n,p),g=9n*inv(8n)%p,zp=39n*inv(64n)%p;
 let q=1n, hs=new Map;for(let i=0;!hs.has(String(q));i++,q=q*g%p)hs.set(String(q),i);
 let ord=1n;while(String(clock(ord,p))!=="1,1")ord++;
 const out=[];for(let e=0n;e<ord;e++){let [,v]=clock(e,p), b=m((8n*J*v*v+K)*inv(P),p),z=m(9n*b*inv(64n),p), a=[];
 for(const t of [1n,-1n])if(z){const i=hs.get(String(m(t*zp*inv(z),p)));if(i!==undefined)a.push([i,Number(t)]);}
 out.push([Number(e),Number(b),a]);}return [Number(g),Number(zp),hs.size, Number(ord),out];
}
const [g,zp,h,o,out]=row(727n); const by=Array.from({length:8},(_,j)=>{const L=out.filter(x=>x[0]%8===j);return [j,L.length,L.filter(a=>!a[1]).length,...[1,-1].map(t=>L.flatMap(x=>x[2]).filter(x=>x[1]===t).length),Math.max(...L.flatMap(x=>x[2]).map(x=>x[0]))]});
const S=[];const lim=60n;
for(const a of E)for(const b of F){if((a-b)%2n)continue;let e=a;while(m(e,T)!==b)e+=A;for(let j=-lim;j<=lim;j++)S.push(e+j*N);}
S.sort((a,b)=>abs(a)<abs(b)?-1:1);
const H=[],seen=new Set;let tested=0,valid=0;
for(const e of S){tested++;let [,v]=clock(e,M);let b=m(8n*J*v*v+K,M);if(!b)continue;let d=0;while(!(b%2n)){b/=2n;d++;}
 if(d<21||d%3||m(b*P,8n)!==1n)continue;valid++;
 for(const [i,t] of out[Number(m(e,727n+1n))][2])if(i<=d/3-3&&!seen.has(t)){seen.add(t);H.push([String(e),d/3,i,t,tested,valid]);}
 if(seen.size===2)break;
}
const total=out.reduce((a,[e,b,v])=>{a[b? v.length?v[0][1]==1?0:1:2:3]++;return a;},[0,0,0,0]);
if(JSON.stringify([g,zp,h,o,total])!=="[92,171,121,728,[108,114,502,4]]")throw Error("orders");
if(JSON.stringify(by[0])!=="[0,91,0,18,15,108]"||JSON.stringify(by[5])!=="[5,91,1,14,12,112]")throw Error("branches");
if(JSON.stringify(H)!=='[["-33390236993168363",7,3,-1,553,81],["-52755503998149611",7,4,1,874,128]]')throw Error("minima");
const A47=row(47n)[4];
if(JSON.stringify(A47[Number(m(BigInt(H[0][0]),23n))][2])!=="[[3,1]]")throw Error("joint");
```

The [raw-label phase fence](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md) suggests keeping the sign and the times marked; the [prime-power Wilson quotient distinction](https://github.com/eliottcassidy2000/math/blob/36bcab2cb43954e8803bd170b9a3ddbdd5368340/01-canon/theorems/THM-4651-giuga-sum-at-p-squared-is-the-wilson-quotient-and-the-korselt-giuga-parity-divide.md) separates the determinant from a stronger congruence; and the [finite seam principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/binary-seam-syndrome-decoder.md) distinguishes two physical comparisons from merely seeing the same start. No descent or actual-prime conclusion is claimed.
