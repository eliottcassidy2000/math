# The first visible Newton jet recovers unit-step square classes

A parity trade on an affine fold chart or on the [physical one-root Hamilton-count cube](https://github.com/eliottcassidy2000/math/blob/91cc64d4cfa55eb6f7f28126a20bf2569ea63926/research/chanpak_physical_affine_cube_prime_power_trade_20261214.md) can be written as
`F(X)=X^C ∏(1−X^h)` in the integral cyclic group ring. The [linear-coefficient read](https://github.com/eliottcassidy2000/abstract-structures/blob/d368b3ae3d761b5e1c7e4afc71e2c4d4cfba09f1/cards/marked-ray-escape/prime-power-parity-trade-second-newton-coefficient.md) is the first entry of a moment transform. At odd places most of this short jet reads the direction class ±h, not which direction was chosen.

## Exact short jet

Let p≥3 be odd prime, e≥2, N=p^e, q=N/p, φ=N−q. Represent all steps by 1≤h<N. Set S=Σ p^v_p(h), k=max(0, floor((S−q)/φ)), ρ=S−kφ. By the [integral overlap theorem](https://github.com/eliottcassidy2000/math/blob/6b63f78b2902f3978b0a9717bd2c1109b62e2357/research/gilbreath_parity_trade_all_prime_power_digits_and_support_20261214.md), the exact common p-content is p^k, and the first digit in Y=1−X starts at degree ρ with coefficient U=(−1)^k ∏(h/p^v_p(h)) mod p. Write G(Y) for that digit divided by U Y^ρ. For every J≤min(p−2,N−1−ρ), work modulo t^(J+1) with Y=1−exp(−t). If u is the number of unit steps, the exact formula is

    log G(1−exp(−t))
      = −(C + (Σ_(h units) h − u)/2)t
        + Σ_(1≤j≤J/2) [B_(2j)/(2j·(2j)!)] (Σ_(h units) h^(2j) − u)t^(2j).

In particular there are no odd logarithmic coefficients of degree 3 through J. Denominators here are units: the coefficients of t/(exp(t)−1) through degree J use factorials at most (J+1)!.

**Integral proof through the overlap.** For k=0 reduce each factor directly: a nonunit factor after normalization has its first possible positive degree at least p, and a unit factor after normalization is [1−(1−Y)^h]/(hY). For k≥1 use π=1−ζ_N. For h=p^v a with v≥1, the binomial expansion below degree p^v+p−1, after excluding terms of coefficient divisible by p, contains only its term aπ^(p^v). The excluded terms have valuation at least φ+1, and φ+1−p^v≥(p−2)q+1≥p−1. This gives a constant normalized nonunit factor modulo π^(p−1); it also gives (ζ_N^q−1)/π^q≡−1 there.

Moreover p/π^φ≡−1 modulo π^(p−1). Indeed Φ_N(1−Y)=Σ_(i=0)^(p−1)(1−Y)^(iq) is monic of even degree φ, constant p, and all middle coefficients are divisible by p. For 1≤j≤p−2, the middle coefficient in degree j is divisible by p²: binom(iq,j)≡(−1)^(j−1) iq/j mod p² and Σ iq=qp(p−1)/2. Evaluate at π, divide by p, and use the remaining terms' relative order at least p−1.

To transfer the relative jet back from ζ_N to the clock, write F/p^k=(X^q−1)V+p²W using the preceding-layer content from the overlap theorem. The p² term has valuation at least N. In (X^q−1)V evaluated at ζ_N, replacing V by any coefficient lift of its mod-p polynomial changes terms only from valuation φ+q=N onward. Thus, after factoring the leading π^ρ, the signed transfer factor agrees with its reduction −Y^q through the whole claimed relative jet. This proves
`G(Y) = (1−Y)^C ∏_(h units) [1−(1−Y)^h]/(hY)` at the stated length. Finally the derivative of log[(1−exp(−ht))/(ht)] is h/(exp(ht)−1)−1/t; integrating its Bernoulli series and subtracting the h=1 series gives the formula.

## Inverse and exact obstruction

Write m=(p−1)/2 and n_s for the number of unit steps in each class h²=s. The total u mod p is already S mod p, hence ρ mod p. If ρ+p−3<N and the coefficients B_2,B_4,…,B_(p−3) are nonzero mod p, the jet through relative degree p−3 recovers **every n_s modulo p**. For j=0,…,m−1 let M_j=Σ_s n_s s^j. The log coefficients yield all these moments: j=0 is u and the others are the displayed coefficients divided by their Bernoulli factor, plus u. The inversion is n_s=m^(−1) Σ_(j=0)^(m−1) M_j s^(−j), since the squares form a cyclic group of order m. In particular if all multiplicities are below p this recovers them as integers. For an irregular or truncated jet, with u and the linear read fixed, the linear map on square-class multiplicity vectors has exactly one missing Fourier coordinate for each zero or unavailable Bernoulli slot. This describes the log jet alone, not extra constraints from the leading unit U or from a particular physical realization.

Directions cannot in general be recovered without an anchor. Replacing an even number of steps h by −h and adding the sum of the replaced original steps to C leaves F unchanged integrally, by the identity 1−X^(−h)=−X^(−h)(1−X^h). Even an unlimited bank of clock precisions cannot reverse that exact symmetry.

At p=7, compare the step banks (1,3,6,6,6), baseline 1, and (2,2,2,2,2), baseline 0. Their 49-clock jets begin (4,4,3,2,1) and (4,4,3,2,3) at degree 5. Appending 49 steps of size 1 to both banks moves them to p-content 7 and first degree 12. They still agree through relative degree 3 and differ at 4. For the physical one-root cube, on any 7-power clock with room, the reconstructed square-class bank is (d−1,1,0) on classes (1,4,2) at d blocks, with counts read modulo 7. This is a decoder for ordinary Hamilton count *histograms of a marked family*, not a selector for p or 7p. It does not give a height bound for an actual prime array. The earlier [curried Pascal response](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md) retains a complete binary response at a changing horizon. Here the marked response keeps odd-place data that a single binary read cannot decode. The argument takes place at one finite place and supplies no global shtuka descent.

## Exact cyclic replay

The replay compares integral cyclic histograms, division by their predicted content, and Horner substitution with the predicted short factors in 1,680 deterministic cases, followed by the two explicit pairs.

```js
const mod=(x,p)=>(x%p+p)%p;
function bin(n,j){let r=1n;for(let i=1;i<=j;i++)r=r*BigInt(n-i+1)/BigInt(i);return j>n?0n:r}
function conv(p,a,b){return a.map((_,i)=>mod(a.slice(0,i+1).reduce((s,x,j)=>s+x*b[i-j],0),p))}
function read(p,e,H,C){
 const N=p**e,P=BigInt(p),q=N/p,ph=N-q;let S=0;
 let a=Array(N).fill(0n);a[C%N]=1n;
 for(let h of H){let z=h,w=1;while(z%p===0){z/=p;w*=p}S+=w;a=a.map((x,i)=>x-a[(i+N-h)%N]);}
 const k=Math.max(0,Math.floor((S-q)/ph)),r=S-k*ph,B=P**BigInt(k),J=Math.min(p-2,N-1-r);
 if(a.some(x=>x%B!==0n))throw Error("content");
 const raw=a.map(x=>mod(Number((x/B)%P),p));
 let got=Array(r+J+1).fill(0);
 for(let i=N-1;i>=0;i--)got=got.map((x,j)=>mod(x-(j?got[j-1]:0)+(j===0?raw[i]:0),p));
 if(got.slice(0,r).some(x=>x)||!got[r])throw Error("order");
 const base=Array.from({length:J+1},(_,j)=>mod((-1)**j*Number(bin(C,j)%P),p));
 let expect=base.map(x=>mod((-1)**(k%2)*x,p));
 for(let h of H){let z=h;while(z%p===0)z/=p;
  const fac=Array.from({length:J+1},(_,j)=>h%p===0?(j===0?z%p:0):mod((-1)**j*Number(bin(h,j+1)%P),p));
  expect=conv(p,expect,fac);
 }
 if(String(expect)!==String(got.slice(r)))throw Error(JSON.stringify({p,e,H,C,k,r,expect,got}));
 return {k,r,jet:expect};
}
let count=0;
for(const [p,e] of [[3,2],[3,3],[5,2],[5,3],[7,2],[11,2],[13,2]])for(let j=1;j<=240;j++){
 const N=p**e,L=1+(11*j*j+3*j)%(2*N);
 const H=Array.from({length:L},(_,i)=>1+(19*i*i+11*i*j+3*j*j+i+j)%(N-1));
 read(p,e,H,(j*j+7*j)%N);count++;
}
const A=[1,3,6,6,6],B=[2,2,2,2,2];
for(const n of [0,49]){let a=read(7,2,A.concat(Array(n).fill(1)),1),b=read(7,2,B.concat(Array(n).fill(1)),0);
 if(a.k!==b.k||a.r!==b.r||String(a.jet.slice(0,4))!==String(b.jet.slice(0,4))||a.jet[4]===b.jet[4])throw Error("example");
 console.log(JSON.stringify({a,b}));}
console.log(count+" deterministic cyclic checks");
```
