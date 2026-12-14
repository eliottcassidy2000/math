# The cyclic parity trade on a physical Hamilton-count cube

The [Gilbreath cyclic digit theorem](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md) requires actual additive marked values. The [Session247 one-root cube](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session247_metagraph_weave_20261110/marked/PROOF.md#4-an-affine-physical-cube-of-every-dimension) meets that requirement: six vertices per block, one named internal arc flip per block, and one apex. Every resulting tournament is strong. In contrast to a [fixed ordinary total with a marked path statistic](https://github.com/eliottcassidy2000/math/blob/fbdc82fb6d2e6e8f1d9cae055e3dc1607d4216fa/research/ramanujan_chan_pak_strong_tournament_path_parity_trade.md), here the ordinary Hamilton path counts themselves vary.

For k blocks that theorem gives H(x)=C+sum g_i x_i, exactly, with

    g_k=2·15^(k−1)
    g_i=43·15^(k−2)+357 sum_(d=1)^(k−i) 15^(k-d-1) 216^(d−1)  (i<k).

Hence even-minus-odd switch banks give exactly Z^C product_i (1−Z^g_i) on any count clock. Their proper switch marginals agree. No unverified independence of path events is used.

Every charge is a 7-adic unit. The first k−1 charges equal 1 mod 7 and the last equals 2. On the clock q=7^b the exact common valuation is

    s=max(0, floor((k−7^(b−1))/(6·7^(b−1)))).

Using the [leading-unit refinement](https://github.com/eliottcassidy2000/math/commit/6b63f78b2902f3978b0a9717bd2c1109b62e2357), after dividing by 7^s, the coefficient at order r=k−s·6·7^(b−1) in Y=1−Z is 2 times (-1)^s mod 7. The baseline factor has constant one in this coordinate and cannot change it. In particular the ordinary seven-residue trade first disappears modulo 7 at k=7, and first disappears modulo 49 at k=13.

For k≥2 the 3-valuations are k−2 for i<k and k−1 for i=k: the first summand in g_i has the lower valuation. On 3^a·7^b the effective count in the 7-formula is therefore k for a≤k−2, 1 for a=k−1, or 0 for a≥k. Retaining more of the 3-clock can expose a unit 7-digit that the coarser report hid. The 3-content on a mixed clock a,b≥1 is zero in valuation because the primitive 7^b component has no charged steps.

At 2 and k≥2 the valuations are 1 for the terminal step, 4 for the penultimate (43+357=400), and 3 for all earlier steps (the d=2 term is the unique minimal valuation). The pure 2^a trade is identically zero for a≤4, and for a≥5 the exact common valuation is max(0, floor((8k+2−2^(a−1))/2^(a−1))).

The absolute path totals retain the old 3-divisor restriction. This verifies a physical transfer of finite-difference content and leading units, not a selector for primes or seven times primes, and not a result about the prime wall.

```js
const v=(x,p)=>{let e=0;while(x%p===0n){x/=p;e++}return e}
const g=(k,i)=>{if(i===k)return 2n*15n**BigInt(k-1);let t=43n*15n**BigInt(k-2);for(let d=1;d<=k-i;d++)t+=357n*15n**BigInt(k-d-1)*216n**BigInt(d-1);return t;};
for(let k=2;k<=70;k++)for(let i=1;i<=k;i++){
 const h=g(k,i);
 if(v(h,7n)!==0||v(h,3n)!==(i===k?k-1:k-2)||v(h,2n)!==(i===k?1:i===k-1?4:3))throw Error('step charge');
}
function hist(k,N){const a=Array(N).fill(0n);a[0]=1n;for(let i=1;i<=k;i++){const s=Number(g(k,i)%BigInt(N));const b=a.map((u,t)=>u-a[(t+N-s)%N]);for(let t=0;t<N;t++)a[t]=b[t]}return a}
for(let k=1;k<=30;k++)for(let b=1;b<=3;b++){
 const q=7**b,N=q,a=hist(k,N),e=Math.min(...a.filter(x=>x!==0n).map(x=>v(x,7n)));
 if(e!==Math.max(0,Math.floor((k-q/7)/(q-q/7))))throw Error('pure seven clock');
}
for(let k=2;k<=8;k++)for(let a=0;a<=Math.min(6,k);a++){
 const N=7*3**a,h=hist(k,N),e=Math.min(...h.filter(x=>x!==0n).map(x=>v(x,7n)));
 const D=a<=k-2?k:a===k-1?1:0;
 if(e!==Math.max(0,Math.floor((D-1)/6)))throw Error('mixed clock');
}
console.log('Checked step valuations through 70 blocks and both histogram formulas');

function B(n,r){if(r>n)return 0n;let f=1n;for(let j=1;j<=r;j++)f=f*BigInt(n-j+1)/BigInt(j);return f}
for(let k=1;k<=40;k++)for(let b=1;b<=2;b++){
 const q=7**b,u=q/7,phi=q-u,s=Math.max(0,Math.floor((k-u)/phi)),r=k-s*phi;
 const h=hist(k,q),v=h.reduce((c,x,j)=>c+B(j,r)*x/7n**BigInt(s),0n)*(-1n)**BigInt(r);
 if(((v-2n*(-1n)**BigInt(s))%7n+7n)%7n)throw Error('wrong leading unit');
}
console.log('Checked the leading Newton unit through forty switch blocks');
```
