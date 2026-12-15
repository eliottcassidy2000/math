# Odd-period Fermat-spine repair needs three symbols, not one binary bit

[The exact period criterion](https://github.com/eliottcassidy2000/math/blob/2193fa160b408a1582331ce035183a40c6253c21/research/ramanujan_fermat_spine_volume_modular_one_bit_repair.md) shows that after the normalized volume W is read modulo 3^k, k≥2, a raw eventual modular residue read can repair the two-fold branch ambiguity when its period P is odd and divisible by 3. This is one raw read, **not necessarily a read that can be compressed to one bit**. Here the external sender must encode independently of the volume read; an adaptive query depending on the volume is a different model.

**Exact alphabet.** For every odd P with 3|P and k≥2, three symbols are necessary and sufficient for a fixed encoding of the external residue. This remains true given the full ternary volume. If P is odd and 3∤P, even the full residue cannot repair. By contrast, for even P the parity is itself one bit. This complements [the second-volume read](https://github.com/eliottcassidy2000/math/blob/68cb36008f5da465a5d8ae81af1cb926384e2963/research/berggren-two-rung-volume-ternary-sharp-lag.md), which *can* be compressed to a Boolean comparison of a residual because that comparison uses both reads.

**Proof.** Let b=min(v₃(P),k−1). Each W class at depth b+1 pairs one even index and one odd index modulo 2·3^b. Each branch enumerates all 3^b phases once, so matching equal volume gives a permutation f of Z/(3^b) from the even phase to the odd phase. It has no fixed point: already modulo three, the volume table pairs (2,0), (1,2), and (1,0). Since 3^b is odd, f has an odd cycle. In a fixed external encoding, the two phases on each matching edge must have disjoint symbol sets. In fact deeper W does not remove these edges: each shallower W has lifts to the deeper table, and any two external phases projecting to the two endpoints are compatible with the deeper candidate indices by CRT. Thus fixing any representative external phase over each vertex gives a coloring of the undirected permutation graph. Its odd cycle rules out two symbols. Three symbols suffice by simply reporting the phase mod 3. For exact W use b=v₃(P), since the same CRT compatibility persists to every depth.

**Sharp loss with only one bit.** In the uniform eventual orbit model, let c_b be the number of odd cycles in f. The minimum branch prediction error with one fixed external bit is exactly c_b/(2·3^b). Indeed each collapsed same-bit edge loses half its equally weighted candidate pair. If the chosen bit varies within a fiber of external phases mod 3^b, write p_i for the fraction assigned 1 on that fiber. Conditioned on the full W report, each candidate branch has uniform external cofactor by CRT. So the error of the best decoder on a pair i,j is (1−|p_i−p_j|)/2. Maximizing the sum of these absolute differences over a cube has a maximizer at a vertex, so varying the bit within a fiber cannot improve on a fixed two-coloring of the cycles. An even cycle cuts every edge and an odd cycle cuts all but one, yielding the formula. For the period-three mod-29 read this is error 1/6, even given exact W. An independent ternary phase symbol has no error.

Finite replay through b=8 finds one single cycle of length 3^b in each case; no all-depth single-cycle assertion is needed or made. The theorem is about decoding the branch, not the success probability of a separate twist orientation test or a rational lift.
```js
for(let b=1;b<=8;b++){
 const P=3**b,M=P*9,E=[],O=[];
 let t=4n;
 for(let s=1;s<=2*P;s++){
  const u=(t-1n)/3n;
  const w=Number(4n*t*(t+1n)*u*u%BigInt(3*P));
  (s%2?O:E)[(w-2)/3]=s%P;
  t=t*t%BigInt(M);
 }
 const f=[];for(let i=0;i<P;i++)f[E[i]]=O[i];
 let s=0,d=0;do{s=f[s];d++}while(s!==0);
 if(d!==P)throw [b,d];
}
```
