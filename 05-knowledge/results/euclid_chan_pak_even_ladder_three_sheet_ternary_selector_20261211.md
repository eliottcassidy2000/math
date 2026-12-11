# The even alternating +2 ladder has three ternary sheets

December 11, 2026. The [odd-length branch](https://github.com/eliottcassidy2000/math/blob/e3d8b17c904bac9772a68608eb408e10d6b326b8/05-knowledge/results/euclid_chan_pak_alternating_ladder_joint_dyadic_ternary_selector_20261211.md) hits each joint dyadic/ternary residue once per period. The other parity of the same [physical +2 ladder](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md) has exactly three sheets: **the starting ternary residue and the phase k mod 3 can be prescribed independently**, along with any odd-start Collatz parity word.

More precisely, let H_e(k) be the lower Hamilton count with 2k extra alternating unit ports. For d,a≥1, in every block of 2^(d−1)3^(a+1) consecutive k at or above max(ceil(d/2),ceil(a/2)), each odd residue modulo 2^d3^a occurs exactly three times, once at each k mod 3. The same holds for H_e(k)+2 considered separately. This is a local modular statement, not three occurrences of the same absolute count.

## Exact ternary derivative after one lost digit

For k≥ceil(a/2) the 9^k terms vanish modulo 3^a, leaving

    G(k) = −385/54 − (22/9)k + (478432/3375 + (8768/225)k)4^k + (73728/49)16^k.

Write b,c,e,h for the linear, 4^k constant, 4^k linear and 16^k coefficients respectively. Suppose m>0 and 3 divides m. Then R=(4^m−1)/(3m)≡7 mod 9: in the binomial expansion the first three contributions are 1, 3(m−1)/2, 3(m−1)(m−2)/2, and for i≥4 each term 3^(i−1) binom(m−1,i−1)/i is divisible by 9. Thus the contributions are 1+3+3. Also 4^(k+m)≡4^k≡1+3k mod 9. Since h is 3-adically integral and (16^m−1)/m is integral, its term vanishes after multiplication by 9 modulo 9. With E=9e=8768/25≡8 and C=27c=478432/125≡8 modulo 9, we get

    9(G(k+m)−G(k))/m
       ≡ −22 + 4^k(E + C R + 3E kR)
       ≡ −22 + (1+3k)(1+6k)
       ≡ 6                         mod 9.

Hence on each residue class i mod 3, the map t↦G(3t+i) has normalized difference quotient 2 mod 3 at every scale: its differences have exactly the 3-adic valuation of differences in t. It maps to Z_3 (check G(0), G(1), G(2) there and use the displayed differences), so it permutes every ternary block of 3^a parameters t. The [earlier dyadic proof](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md) gives parameter modulus 2^(d−1) for each odd residue mod 2^d; it is coprime to the ternary parameter modulus 3^(a+1). This proves the joint statement.

## Replay

```js
const replay=()=>{
const e=[[1n,-385n,54n,0n],[1n,-22n,9n,1n],[4n,478432n,3375n,0n],[4n,8768n,225n,1n],[9n,18249057n,12250n,0n],[9n,21384n,175n,1n],[16n,73728n,49n,0n]];
const l=330750n, pow=(b,k,m)=>{let x=1n;while(k){if(k&1n)x=x*b%m;b=b*b%m;k>>=1n;}return x;};let cases=0;
for(let d=1;d<=7;d++)for(let a=1;a<=4;a++){
const n=(1n<<BigInt(d))*3n**BigInt(a), mod=l*n, base=BigInt(23+Math.max(Math.ceil(d/2),Math.ceil(a/2)));
const P=e.map(([b])=>pow(b,base,mod)); const S=new Map();
for(let j=0n;j<3n*n/2n;j++){
 const k=base+j;
 let z=e.reduce((s,[b,c,w,h],i)=>s+c*(l/w)*P[i]*(h?k:1n),0n);z=(z%mod+mod)%mod;
 if(z%l!==0n||(z/l)%2n!==1n)throw Error([d,a]);
 const q=z/l,X=S.get(q)||0, r=1<<Number(k%3n);
 if(X&r)throw Error("duplicate phase");
 S.set(q,X|r);cases++;e.forEach(([b],i)=>{P[i]=P[i]*b%mod;});
}
if(BigInt(S.size)!==n/2n||Array.from(S.values()).some(x=>x!==7))throw Error("miss");
}
return cases;
};
if(replay()!==45720)throw Error("unexpected sample count");
```
