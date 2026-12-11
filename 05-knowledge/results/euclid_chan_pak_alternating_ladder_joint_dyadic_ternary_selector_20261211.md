# Joint dyadic and ternary steering on one alternating +2 tournament ladder

December 11, 2026. The [unsigned alternating height formula](https://github.com/eliottcassidy2000/math/blob/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82/05-knowledge/results/euclid_chan_pak_unbounded_alternating_port_unsigned_selector_20261211.md) already gives dyadic coverage. The odd-length branch has an independent ternary clock, exactly, not just in distribution.

Let H(k) be the lower Hamilton count after 2k+1 extra unit-width ports with alternating types A,B; the same literal arc changes it to H(k)+2. For d≥1 and a≥1 let K=max(ceil(d/2),ceil(a/2)). In **every** block of 2^(d−1)3^a consecutive k at or above K, H(k) visits every odd residue modulo 2^d3^a exactly once. The same holds for the upper count separately. This is joint modular selection, not coverage of all odd integers.

## The ternary clock

Modulo 3^a beyond k≥ceil(a/2), the 9^k term in the odd-branch formula drops out (its coefficient denominators are 3-adic units). The rest is

    G(k) = −445/6 − 10k + (331066/375 + (4284/25)k)4^k + (240768/49)16^k.

It lies in Z_3: the only denominators involving 3 are in the two constants A=−445/6 and C=331066/375; 3A+3C≡0 mod 3, while 4^k≡1 mod 3. For every positive jump m, (4^m−1)/(3m)≡1 mod 3, by binomial expansion and repeated cubing. Also v₃(16^m−1)≥1+v₃(m). The 4^k linear coefficient D=4284/25 and the 16^k coefficient E=240768/49 both have v₃≥2. Thus in the difference quotient (G(k+m)−G(k))/m, these contributions vanish modulo 3; only −10 and the change in C4^k matter. The latter contributes 3C mod 3. Consequently

    (G(k+m)−G(k))/m ≡ −10 + 331066/125 ≡ 1 mod 3,
    v₃(G(k+m)−G(k)) = v₃(m).

Hence G permutes every residue modulo 3^a as k ranges over a complete residue block. The previous dyadic tail has the corresponding exact valuation 1+v₂(m) and hits exactly the odd residues, with parameter period 2^(d−1). These parameter periods are coprime, so CRT gives the exact joint statement, over any block in the stable range.

## What this lets one prescribe

An odd-start shortcut Collatz parity word of length d specifies exactly one odd residue modulo 2^d. Independently request any input residue mod 3^a; there is exactly one switch in each parameter block with those reads on its lower count. If the word has s odd letters and affine numerator carry b, the final iterate is (3^s H+b)/2^d. Its reachable residues mod 3^a, with that parity word fixed, are exactly one coset modulo 3^min(s,a), each with multiplicity 3^min(s,a) in the full joint block restricted to the word. This separates a genuine affine constraint at the output from a supposed restriction at the input. The two endpoints are still tied by a count gap of two.

The [archived planar Jacobian-one branch lift](https://github.com/eliottcassidy2000/math/blob/b1a7c652d0926142f633f5929baeaf6217ab2b40/05-knowledge/results/collatz_jacobian_lift_and_normalized_height_20261209.md) asks when locally compatible branches glue to one positive integer. Here all finite local prescriptions above are realizable by actual tournaments, but the ladder index can change with the depth. This does not construct one integer realizing an infinite prescribed address, and does not address convergence.

## Exact modular replay

```js
const replay=()=>{
const e=[[1n,-445n,6n,0n],[1n,-10n,1n,1n],[4n,331066n,375n,0n],[4n,4284n,25n,1n],[9n,66378969n,12250n,0n],[9n,59928n,175n,1n],[16n,240768n,49n,0n]];
const l=36750n, pow=(b,k,m)=>{let x=1n;while(k){if(k&1n)x=x*b%m;b=b*b%m;k>>=1n;}return x;};let cases=0;
for(let d=1;d<=8;d++)for(let a=1;a<=5;a++){
const n=(1n<<BigInt(d))*3n**BigInt(a), mod=l*n, base=BigInt(19+Math.max(Math.ceil(d/2),Math.ceil(a/2)));
const P=e.map(([b])=>pow(b,base,mod)); const S=new Set();
for(let j=0n;j<n/2n;j++){
 const k=base+j;
 let z=e.reduce((s,[b,c,w,h],i)=>s+c*(l/w)*P[i]*(h?k:1n),0n);z=(z%mod+mod)%mod;
 if(z%l!==0n||(z/l)%2n!==1n)throw Error([d,a]);
 S.add(z/l);cases++; e.forEach(([b],i)=>{P[i]=P[i]*b%mod;});
}
if(BigInt(S.size)!==n/2n)throw Error([d,a,S.size]);
}
return cases;
};
if(replay()!==92565)throw Error("wrong sample count");
```
