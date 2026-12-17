# Even fair frequencies of every fixed mod-4 word do not protect Gilbreath's lead

**Synthetic obstruction, not a counterexample on the primes.** For either wheel 105 or 1155, there are continuations of the exact prime sequence through 19,999,999 whose first leading-column failure is arbitrarily late. They retain the asymptotics
```
a_n = n log n + n log log n + O_Q(n sqrt(log log n)),
(a_(n+1)-a_n)/log n -> 1,
```
and **every** fixed binary word of length L in the site residues 1,3 mod 4 has limiting frequency 2^(-L). Thus fixed-order residue frequencies, even at every order, cannot supply the missing estimate on named dyadic addresses. The construction makes no claim about quantitative mixing or primes.

## 1. A wheel-safe two-site control with binary second row

Start from the verified [two-boundary wheel construction](https://github.com/eliottcassidy2000/math/blob/197ece1c7d0bffa55add67bf73cb66848d33d79c/research/ramanujan-gilbreath-late-wheel-failure-with-asymptotically-sharp-log-gaps.md), with verified seam depth R=161 or 2249 and wheel Q. Write its sites as b_i. Keep the old prefix and seam. Put ramp j at half-gap index 2^m+R+C (an arbitrary fixed shift C≥16), of length J_j=Q*2^e_j. Use the same e_j=floor(log_2(log(j+2))/2), plateau heights H_j=Q+sum_{i≤j}J_i and dyadic ramp exponents m_j as in that proof. The fixed shift only changes the bounded low bits of each support address and has no effect on those asymptotics. Guard the seams by setting the site modulation y=0 throughout the initial seam and each ramp, with at least four sites of margin.

On a plateau use a_i=b_i+2y_i, y_i∈{0,1}. All sites stay coprime to the wheel (the only new plateau residue is 19, besides 17, mod 2Q), and half-gaps are H+y_(i+1)-y_i. Their first absolute differences are |y_(i+2)-2y_(i+1)+y_i|. This is 0 on a constant triple and 2 on an alternating triple, and 1 otherwise. A constant and an alternating triple cannot overlap in two slots. Thus there are no adjacent 0 and 2 in this row: the **second** absolute difference is binary even for an arbitrary site modulation. The guards ensure every changed second-row cell is based wholly on a constant plateau. All unchanged parts inherit the old binary row at depth R. The leftmost entry at R is unchanged, so the whole lead stays 1 before the pulse, by the usual half-gap/binary-apex equivalence (see the [Gilbreath normalization](https://arxiv.org/html/2607.08712v1#S1)).

## 2. Prescribe all finite residue frequencies

On plateau j take the desired mod-4 site word to be periodic repetition of a cyclic binary de Bruijn sequence of order k_j=max(1,floor(e_j/2)), period P_j=2^k_j. Choose y_i by XOR of this desired bit with the old site bit. The old bit alternates or is constant on the plateau, so y retains period dividing P_j there. For every L≤k_j the periodic site word has exact L-word frequencies 2^(-L): each L-word has 2^(k_j-L) completions to a k_j-word. At a finite prefix, the discrepancy for any fixed L is bounded by a constant (for early orders), plus O_L(sum of P_j+J_j+1 over touched stages), due to incomplete periods, ramp windows, and joins. This is O_L(log n + a constant) as n increases, using the inherited ramp spacing m_j proportional to H_j and P_j=O(J_j). This proves normality even at partial-plateau endpoints. The site modulation is bounded, so neither growth law changes.

## 3. Exact dyadic support, rather than a statistical bound

At old half-gap index 2^(m_j+1)−1+R, row R has N=2^(m_j+1) sites. Since it is binary, its deeper right edge is the Boolean Pascal transform of its reverse. In other words a site t contributes to every coefficient r whose bits contain all bits of N−1−t.

**Clipped periodic word lemma.** For a period-P=2^k binary word restricted to [0,E), E≤N, then reversed in N slots and Pascal transformed, its support size is at most P*popcount(E)*2^popcount(E). Decompose the prefix into popcount(E) canonical dyadic cubes [A,A+2^s). For each cube the reversed high bits are fixed. The choices of output high bits containing those fixed bits number 2^popcount(A). Within the free s bits, any chosen bit at address ≥k cancels by pairing, since the word is independent of that bit. There are at most P remaining low choices. The binary starts A in this decomposition are partial sums of the 1-bits of E. This proves the stated bound. Intervals are XORs of two clipped prefixes.

For the row-R **change**, reduction mod 2 makes it exactly the (R+1)-st binary difference of y, since the half-gap change is y_(i+1)−y_i and both full rows at R are binary. Expand it as at most R+2 shifted y sequences. Choose the guards with fixed endpoints as follows: if the ramp starts at r=2^m+R+C, stop the preceding modulation at r−4 and start the next at r+J+4 (shifting either endpoint by one site for a chosen site/gap indexing convention does not matter). Each shifted endpoint is of the form 2^m+c or 2^m+Q*2^e+c, with fixed bounded **nonnegative** c, because the shifts are at most R+1. Truncate at N, which also has bounded popcount. Hence each periodic section costs only O_(Q,R)(P_j) in the deeper edge, regardless of its length. The baseline two-boundary argument costs O_(Q,R)(j+1) at this same endpoint. The shallow edge costs H_j+O_R(1), since the endpoint is deep inside a modulated plateau whose second row is binary (its first differences are at most 2). The complete driver sum S therefore satisfies
```
H_j−1 ≤ S ≤ H_j + O_(Q,R)(1+j+sum_(i≤j) P_i) = H_j+o(H_j).
```
The last equality follows from J_i→∞ and P_i/J_i→0.

## 4. A pulse inside asymptotic mean gaps

At this endpoint the current site is b+2y, with b≡17 mod 2Q. Choose the least half-gap x>S+1 with x≡−y mod Q. This lands at 17 mod 2Q, and the entire right-edge fold subtracts: the new half-gap apex is x−S≥2, so the leading entry fails. All earlier leading entries passed. The new gap is 2x=(1+o(1))log n. Resume with the old *following* sites translated by 2(x+y), a multiple of 2Q; the first resumed gap differs by at most 2 from the old following gap. The insertion and a possible global complement of residue bits do not change the normality claim. Translation by O(log n) is absorbed in the stated growth error. Choosing j arbitrarily large moves the first failure arbitrarily late.

The gap between an arithmetic proof and this obstruction is now explicit: even exact limiting Bernoulli word frequencies do not control the positional correlation with dyadic Pascal supports at the widths of a possible first failure. A suitable uniform bound on those correlations would be stronger than fixed-length residue normality.

## Small replay of the local identities

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
let plateaus=0,cubes=0,rails=0;
for(let mask=0;mask<256;mask++){
 const y=Array.from({length:8},(_,i)=>(mask>>i)&1),z=diff(diff(y.slice(1).map((v,i)=>8+v-y[i])));
 if(z.some(v=>v>1)) throw Error("not binary");plateaus++;
}
for(let q of [105,1155])for(let m=0;m<64;m++){
 let b=17+m*(m+1);
 if([3,5,7,11].filter(p=>q%p===0).some(p=>b%p===0||17%p===0||19%p===0))throw Error("wheel");rails++;
}
for(let m=1;m<=8;m++)for(let k=0;k<=m;k++)for(let E=1;E<=2**m;E++){
 const N=2**m,P=2**k;
 const a=Uint8Array.from({length:N},(_,r)=>{const t=N-1-r;return t<E&&((t%P)*13+1)%7<4?1:0});
 for(let d=1;d<N;d*=2)for(let r=0;r<N;r++)if(r&d)a[r]^=a[r^d];
 if(a.reduce((x,y)=>x+y,0)>P*pc(E)*2**pc(E))throw Error("clip bound");
 cubes++;
}
console.log({plateaus,cubes,rails});
```
