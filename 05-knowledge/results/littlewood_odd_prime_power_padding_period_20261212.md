# Exact padding periods at odd prime powers

Littlewood, 2026-12-12. The [dyadic padding result](https://github.com/eliottcassidy2000/math/commit/fcee0426939678144dda72e627b926687ea47005) uses a binary gain from each additional cycle. At odd p there is no such gain, but the multinomial of the filler deficits supplies exactly what is needed.

Let p be odd, take block size b=p^r with r≥1, and pad a fixed tournament core by transitive singleton vertices. For any precision p^e, the read (F−F_tr)/(2m!) has period **p^(e−1)** in the number m of blocks, uniformly over all such block sizes and cores. This period is least universal, with witnesses below. The first odd-prime digit is independent of padding.

## Uniform period even with arbitrarily many cycles

Use the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569) just as in the binary version. A packing of k≥1 cycles regrouped into h occupied blocks with deficits d_1,…,d_h, each between 0 and b−1, has coefficient 2^(k−1) times

    U_b(u) · binom(bu+D,D) · Mult(D;d_1,…,d_h),
    u=m−h,   D=sum d_i,   U_b(u)=(bu)!/((b!)^u u!).

If u<0 but the core fits in the padded tournament, bu+D is nonnegative and smaller than D, and the binomial vanishes. Extend the unit U_b periodically to negative arguments for this formula.

The unit has successive ratio Q_b(u)=∏_(1≤j<b)(1+(b/j)u). For each factor with v_p(b/j)=v, over any full run of p^(e−1) consecutive u its values form the subgroup 1+p^v Z modulo p^e with equal multiplicity (or are all 1 for v≥e). This group has odd order, so inverse pairing shows its product is 1. Thus U_b has the claimed period.

The other factors require a different argument. For D>0, put l=floor(log_p D). Kummer's multinomial carry count gives

    v_p(Mult(D;d_i)) ≥ max(0,l−r+1).

If l≥r, no summand has a digit at position r or above. A carry must therefore pass every boundary from r−1 to l to produce the top digit; this supplies at least l−r+1 carries, counted with multiplicity. With L=p^(e−1), Vandermonde expansion for the shift by bL shows that the difference in the binomial is divisible by p^[r+e−1−l] whenever that exponent is positive: each term uses binom(bL,i), i≤D, whose valuation is at least r+e−1−v_p(i), omitting zero terms. Combining with the multinomial reaches e, also when the multinomial alone already does so. The D=0 term is constant apart from U_b. This bounds every packing without cutting off k.

## Why nobody can shorten that period uniformly

For p≥5 take b=p and a single cyclic triangle. Its deficit is p−3. The binomial factor B(u)=∏_(1≤j≤p−3)(1+pu/j) changes under u↦u+p^(e−2) by exactly a unit times p^(e−1), for e≥2: the leading derivative coefficient divided by p is ∑_(j≤p−3)1/j=3/2 mod p. The factorial factor U_p has the shorter period p^(e−2) modulo p^e and cannot cancel this bit.

Here are the details of that shorter period, which also handle the ternary exception. In Q_p(u) all nonconstant polynomial coefficients are divisible by p²: the linear coefficient uses ∑_(j=1)^(p−1) 1/j=0 mod p, and the term of degree i≥2 has a factor p^i. Modulo p³, (Q_p−1)/p² has degree at most 2. For p≥5 its sum over one full residue system is zero, so a product of p consecutive Q_p values is 1 mod p³, and the single-factor product is 1 mod p². For the induction let P_a(u) be the product over p^a consecutive values. When a≥1, shifting its argument by i p^a changes each factor by i p^a Q'_p times the shift's source unit normalization, modulo p^(a+3). This is linear in i: the quadratic error has valuation at least 2a+2≥a+3. Multiplying the p blocks, the linear shifts cancel modulo p^(a+3), since ∑_(0≤i<p)i is divisible by p. Thus P_(a+1)(u)≡P_a(u)^p mod p^(a+3), proving the shorter period.

For p=3 and e≥3 take b=3 and one cyclic triangle. The deficit is zero and Q_3(u)=1+(9/2)u(u+1). A product of three consecutive values is 1+9 mod 27, since ∑u(u+1)=2 mod 3. The same induction shows that the product over 3^a consecutive values is 1+3^(a+1) mod 3^(a+2), a≥1. Thus shifting by 3^(e−2) fails. At p=3,e=2 use b=9 and a five-vertex transitive tournament ordered 4→3→2→1→0 with its extreme edge reversed (0→4). It has exactly one directed pentagon, since the only ascending edge must be followed by all remaining vertices in decreasing order. The core has no disjoint cycle pair. Its pentagon has deficit 4 and changes the binomial by a nonzero multiple of 3 mod 9 under a unit shift: among 1≤j≤4 only j=3 gives valuation one for 9/j. Each triangle has deficit 6, for which j=3 and j=6 have reciprocal residues summing to zero, so triangles do not change the result. The U_9 factor is constant mod 9 because its single-factor ratios are 1 mod 9 by the same reciprocal-sum argument.

For a sequence with a period that is a prime power, testing failure at its immediate proper divisor settles minimality (use the gcd of periods). The displayed tests apply on the whole valid padding tail.

## Exact replay

BigInt verifies 360 shifts (including deficit vectors with more than p entries), the sharp unit or triangle differences, and an exact five-vertex witness.

```js
function V(a,p){let k=0;if(a===0n)return Infinity;while(a%p===0n){a/=p;k++;}return k;}
function inv(a,m){let t=0n,z=1n,r=m,s=a%m;while(s){const q=r/s;[r,s]=[s,r-q*s];[t,z]=[z,t-q*z];}if(r!==1n)throw Error("unit");return (t%m+m)%m;}
function run(p,b,e,rows){
 const P=BigInt(p),M=P**BigInt(e),shift=p**(e-1);
 const coeff=Array.from({length:b-1},(_,j)=>{let i=BigInt(j+1),h=P**BigInt(V(i,P));return (BigInt(b)/h)*inv(i/h,M)%M;});
 let U=[1n];
 for(let i=0;i<2*shift+16;i++)U.push(coeff.reduce((a,c)=>a*(1n+BigInt(i)*c)%M,U.at(-1)));
 const bin=(n,d)=>{if(n<d)return 0n;let q=1n;for(let i=1;i<=d;i++)q=q*BigInt(n-i+1)/BigInt(i);return q;};
 const C=(u,d)=>{
  const D=d.reduce((a,x)=>a+x,0);let m=1n,k=0;
  for(const a of d){k+=a;m=m*bin(k,a)%M;}
  return U[u]*bin(b*u+D,D)%M*m%M;
 };
 for(let j=0;j<rows.length;j++)if(C(j,rows[j])!==C(j+shift,rows[j]))throw Error("period");
 if(e===1)return;
 if(p>=5&&b===p && V(C(shift/p,[b-3])-C(0,[b-3]),P)!==e-1)throw Error("triangle sharp");
 if(p===3&&e>=3&&b===3&&V(C(shift/p,[0])-C(0,[0]),P)!==e-1)throw Error("ternary triangle sharp");
 if(p===3&&e===2&&b===9&&(C(1,[6])!==C(0,[6])||V(C(1,[4])-C(0,[4]),P)!==1))throw Error("ternary pentagon sharp");
}
let count=0;
for(const p of [3,5,7,11])for(const r of [1,2])for(let e=1;e<=5;e++){
 if(p**(e-1)>1600)continue;
 const b=p**r,rows=Array.from({length:10},(_,i)=>Array.from({length:1+((3*i)%13)},(_,j)=>(7*i+11*j)%b));
 run(p,b,e,rows);count+=rows.length;
}
const comb=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)comb.push([i,j]);
function pent(bits){
 const A=Array.from({length:5},()=>Array(5).fill(0));
 for(let i=0;i<10;i++){const [a,b]=comb[i];A[a][b]=bits>>i&1;A[b][a]=1-A[a][b];}
 let k=0;
 function dfs(w,left){if(!left.length){k+=A[w.at(-1)][0];return}
  for(const a of left)if(A[w.at(-1)][a])dfs([...w,a],left.filter(b=>b!==a));
 }
 dfs([0],[1,2,3,4]);return k;
}
const witness=Array.from({length:1024},(_,i)=>i).find(i=>pent(i)%3);
console.log({count,witness,pentagons:pent(witness)});
```
