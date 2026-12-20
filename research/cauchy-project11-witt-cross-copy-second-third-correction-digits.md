# Binary Witt cross-copy contrast: the second and third correction digits

[Heraclitus's aligned isometry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/96dba020702cfefc1c3b37bf6673d6368833abd3/research/heraclitus-project11-witt-aligned-tail-cross-copy-isometry.md) identifies the sharp pivot and tail separation J=binom(a+2,2)+a for binary copy counts 2^a and 2^b, b>a>=2. [Erdős's concurrent first-correction result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/94b6225d3ae88dafc90487b267576a1483038113/research/erdos-project11-witt-cross-copy-first-correction.md) gives the first additional offset J+4. Keep the same named aligned coordinates and write L,x,C,B,E for the logarithmic pivot, limit, and first three scalar correction coefficients of the [binary expansion](https://github.com/eliottcassidy2000/math/blob/c0dfa972496901687ce57a438f8c4f966ec1db2c/research/cauchy-project11-binary-witt-third-correction-resonance.md). With Δ for chart b minus chart a, the exact valuations are
```
(v(ΔL),v(Δx),v(ΔC),v(ΔB),v(ΔE)) = (J,J,J+4,J+7,J+10).
```
In particular the next two normalized finite contrasts, after subtracting the preceding cross-copy terms, have eventually exact first nonzero digits at 2r+J+7 and 3r+J+10. This is a fixed-pair statement as r tends to infinity, not a uniform starting depth in the number of copies. No assumption about a restricted operator bank or global descent.

**Proof.** For n=2^s put D_j=1+sum_s x^(n−1)/2^(js), the denominator at order j. Each D_j for j=1,2,3 is a unit. Its difference between charts has valuation J−j: the s=1 term is Δx/2^j and the other terms have valuation at least J+4(n−2)−js, strictly larger. Use the individual valuations v(L)=v(x)=4, v(C)=7, v(B)=14 and v(E)=13 for both charts. The differences of L and x have valuation exactly J by the cited pivot and ordinary tail calculations.

- For C, the pivot numerator difference Δ(L²/2) has valuation J+4 because v(L_b+L_a)=5. The denominator contribution has valuation J−1+7=J+6. This rederives the binary slice of Erdős's result.
- For B, the pivot numerator difference Δ(L³/6) has valuation J+7: the three unit products in the difference of two cubes sum to an odd unit. The s=1 delayed quadratic term is C²/8 and its difference has valuation J+9. For s>=2 its two product differences have valuations at least J+12+4(n−2)−(2s+1) and J+14+4(n−3)−(2s+1), respectively, each greater than J+7. Denominator change contributes J−2+14=J+12. So the pivot alone gives the second offset. This holds despite the cancellation that raises the individual B to valuation 14.
- For E, the pivot numerator Δ(L⁴/24) has valuation J+11, by factoring the fourth-power difference (the two even sums have valuations 5 and 9). The s=1 delayed term is CB/8, whose difference has valuation at least J+11. At s>=2 the CB term differences are bounded below by J+14+4(n−2)−3s and J+21+4(n−3)−3s, and the C³ term differences by J+18+4(n−3)−3s and, when n>=4, J+21+4(n−4)−3s; all are strictly above J+10. The binary factor (n−1)(n−2)/6 is odd at s>=2. The denominator change alone has valuation J−3+13=J+10, so an estimate that freezes the denominator misses the actual cubic separation.

For a quotient -N/D, one can take ΔN and the old normalized coefficient times ΔD over the new unit denominator; distinct valuations give the claimed digit exactly. The finite-depth statements then follow by comparing the two convergent coefficients at each of their established orders. Binary ultrametricity gives the same valuations for every b>a once proved for adjacent copies.

Three inputs from the archive: [dyadic polarized Frobenius](https://github.com/eliottcassidy2000/math/commit/b0e9efd782cae281aeb6338f17432a1733d1363b) distinguishes changing the named slope from changing the trace; [growing Ferrers carry chambers](https://github.com/eliottcassidy2000/math/commit/abb7afa05fcd7d80b6175cda34308b3c684d4ae8) distinguish phase control from a genuine prime successor; [the rational-ray cover](https://github.com/eliottcassidy2000/math/commit/9096f040c7fe20c574336cf4e06be809976efc01) separates a common-scale limit from its coupled correction. The marked-path-and-jets atlas warns not to identify formal or rational jet data with the actual integral reduction. The next named test in this chart is to separate the parameter variation of the fourth-order unit mode's amplitude from its already known root variation.

**Replay:** independent binary ghost residues and the three coefficient formulas give 88 copy-count pair comparisons. At a=2,b=3 the five first differing digits are (8,8,12,15,18).
```js
function pow(a,n,m){let y=1n;a%=m;for(;n;n>>=1n,a=a*a%m)if(n&1n)y=y*a%m;return y}
function coords(p,a,L,K){const cs=[];for(let i=0;i<=L;i++){
 const d=p**BigInt(i),m=d*p**BigInt(K);let z=p**BigInt(a);
 for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(cs[j],p**BigInt(i-j),m);
 z=(z%m+m)%m;if(z%d)throw Error('integral');cs.push(z/d);}
 return cs;}
function limit(p,c,K){
 const Q=p**BigInt(K),v=p===2n?4n:p-1n;
 const r=BigInt(K+2),R=p**r;
 const e=(1n-pow(c,R,Q*R))/R;
 let x=0n;
 for(let i=0;i<=K;i++){
  let y=e;
  for(let s=1n;v*p**s-s<BigInt(K);s++){const z=p**s;y-=pow(x,z,Q*z)/z;}
  x=(y%Q+Q)%Q;
 }return x;
}
const mod=(x,m)=>(x%m+m)%m;
function compute(a,r,k){
 const H=3*r+k+36, Q=1n<<BigInt(H), T=1n<<BigInt(r), K=1n<<BigInt(k), R=Q<<8n;
 const c=coords(2n,a,a+r,H), x=limit(2n,c[a],H)|0n;
 const L=(pow(c[a],R,Q*R)-1n)/R, inv=n=>pow(mod(n,Q),(Q>>1n)-1n,Q);
 const div=(n,d)=>{while(d%2n===0n){if(n%2n!==0n)throw Error("division");n/=2n;d/=2n;}return mod(n*inv(d),Q)};
 const sum=(j,i,pol,d=1n)=>{let t=0n;for(let s=1;4*(2**s-i)-j*s<H+12;s++){const n=1n<<BigInt(s);if(Number(n)<i)continue;t=mod(t+div(pol(n)*x**(n-BigInt(i)),d*n**BigInt(j)),Q);}return t;};
 const C=mod(-div(L*L,2n)*inv(1n+sum(1,1,()=>1n)),Q);
 const B=mod(-(div(L**3n,6n)+sum(2,2,n=>C*C*(n-1n),2n))*inv(1n+sum(2,1,()=>1n)),Q);
 const E=mod(-(div(L**4n,24n)+sum(3,2,n=>C*B*(n-1n))+sum(3,3,n=>C**3n*(n-1n)*(n-2n),6n))*inv(1n+sum(3,1,()=>1n)),Q);
 return [L,x,C,B,E];
}
function val(n){let v=0;if(n===0n)return Infinity;while(n%2n===0n){v++;n/=2n;}return v;}
const facts=[];
for(let a=2;a<=12;a++)for(let b=a+1;b<=15;b++){
 const J=(a+1)*(a+2)/2+a;
 const l=compute(a,3,J+15),r=compute(b,3,J+15);
 const v=l.map((x,i)=>val(r[i]-x));
 if(v.join()!==[J,J,J+4,J+7,J+10].join())throw Error([a,b,J,v]);facts.push([a,b,v]);
}
console.log({pairs:facts.length,small:facts[0]});
```

**Polynomial reads on the correction coordinates.** Applying [Neményi's simultaneous Newton read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3b1f45eadd9210e77eb3f20cd2cfc4acbbf1586e/research/nemenyi-project11-witt-cross-copy-vandermonde-smith.md) to C, B or E gives Smith valuations sum_(i<j)(J(a_i)+sigma), where a_i are the increasing copy exponents and sigma is 4, 7 or 10. Indeed the j-th Newton column is divisible by that power on every row, and the quotient is triangular with unit diagonal. For copy counts 4,8,16 the quadratic-read valuations are (0,12,29), (0,15,35), and (0,18,41), respectively. This is for the separate normalized coefficient registers, not for extracting them from one unsplit read at arbitrary depth.
