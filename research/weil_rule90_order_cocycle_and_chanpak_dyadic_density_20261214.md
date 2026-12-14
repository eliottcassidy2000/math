# Rule 90 needs an order correction, and binary count shadows can fake prime targets

## 1. Exact second bit at a dyadic scale

For a nonnegative integer tape h put S h_i = h_(i+1), D=S−1, F(h)=|Dh| and u_t=(-D F^t(h))_+ coordinatewise. Thus F^(t+1)(h)=D F^t(h)+2u_t, exactly. Iteration gives

    F^n(h) = D^n h + 2 Σ_(0≤t<n) D^(n−1−t) u_t.

After reduction modulo 4, each u_t only needs the bit [right<left] AND (right XOR left in parity). Rule 90 supplies the latter. In particular, order on even differences is irrelevant at this precision. The sum is a binary Pascal-cone read of the marked odd comparisons, not a new nonlinear update rule on parities.

For n=2^k with k≥1, the exact mod-4 equation at site i is

    F^n(h)_i ≡ h_i + h_(i+n) + 2 h_(i+n/2)
              + 2 Σ_(0≤t<n) ((1+S)^(n−1−t) (u_t mod 2))_i   (mod 4).

Indeed, for 0<j<2^k, v₂(binomial(2^k,j))=k−v₂(j): use binomial(2^k,j)=(2^k/j)binomial(2^k−1,j−1), with the latter factor odd by Lucas. The midpoint is the only surviving interior coefficient modulo 4. More generally at modulus 2^s the signed linear term has exactly the grid of surviving positions divisible by 2^max(0,k−s+1). The nonlinear order term is still needed. On prime half-gaps the parity field can be extracted directly from consecutive labels (p−1)/2 modulo 2, as in the [retarded Pascal pulse construction](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md).

## 2. A real order wall invisible to arbitrarily precise input residues

For any depth n≥2 and any M divisible by 4, take L>M and the positive tail (2^(n−1)L,2^(n−2)L,…,L). Vary only the first cell x around X=(2^n−1)L. At row t, to the right of the first cell, the same descending geometric tail has been shortened by t and its first value is 2^(n−1−t)L. Until the last fold the variable cell is x minus the sum of these successive centers. Since the final center alone is L, at x=X−1 and x=X+M−1 the first cell is strictly greater than every other cell of every row of length at least three. The final output is |x−X|. The two inputs agree mod M and have identical complete order information on all rows of length at least three, but their outputs are 1 and M−1, different mod 4. The two real linear branches meet continuously at X; their integer residues cross different sign branches. This obstruction is on unrestricted positive tapes, not a conjecture about arbitrary consecutive-prime realizations.

A finite actual-prime instance at depth four, even with labels congruent termwise mod 16:

| Six consecutive primes | half-gaps and subsequent rows |
|---|---|
| 113359,113363,113371,113381,113383,113417 | (2,4,5,1,17) → (2,1,4,16) → (1,3,12) → (2,9) → 7 |
| 234319,234323,234331,234341,234343,234361 | (2,4,5,1,9) → (2,1,4,8) → (1,3,4) → (2,1) → 1 |

The rows of length ≥3 agree in every comparison and the two penultimate rows agree mod 8. Only the final comparison changes between the two triangles. This is an interior window, not a counterexample at Gilbreath's left wall. The targeted open step is to constrain the marked odd comparisons on the wall by arithmetic, rather than adding more bits to the input residue tape alone.

## 3. Chan–Pak: exact sevenfold Hamilton-path count pairs fill the odd binary shadows without realizing the primes

Let H(T) be the number of directed Hamilton paths of a tournament. Transitive concatenation (all arcs from each earlier block to each later block) multiplies H: every path visits the blocks once and in their prescribed order. Use the audited [matched pair](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/research/alexander_paley_sevenfold_chanpak_golden_quintic_20261213.md) with H=593 and H=7·593, and the three blocks with H=3 (directed triangle), 175 (mod-7 circulant with differences {1,2,3}) and 189 (Paley(7)).

For every s≥1, 3 and 175 generate all odd units mod 2^s. For s≤3 check mod 8, where 3 and 175≡7 generate the four units. For s≥3, 9=3² generates the subgroup 1 mod 8: v₂(9^(2^j)−1)=j+3 by repeated factorization (each new sum factor has valuation one). That subgroup has size 2^(s−3). Since exponents are taken in a finite group, use only nonnegative powers.

Given any odd u and finite precision s, append the same transitive list of gadgets to both seed tournaments. Take one Paley(7) and enough copies of the first two blocks so 593·189·3^a·175^b≡u mod 2^s. The resulting exact integer pair (N,7N) satisfies N≡u mod 2^s and 189|N. In particular for u=p an odd prime, none of these pairs equals (p,7p). The odd 2-adic limit is a limit of genuinely realized, but incorrect, integer pairs. This is a precise obstruction to residual-count tests at any fixed binary precision, not a barrier to a construction with an independent size bound that turns congruences into equality. The underlying question is in [Chan–Pak](https://arxiv.org/abs/2308.10214).

## 4. Absolute geometry: two commuting lift systems, not one lift with both naive markings

The characteristic-two identity (S−1)^(2^k)=S^(2^k)−1 suggests identifying time in the difference coordinate with dilation of the space shift. Over Z[S] there are actually two systems of commuting lifts of prime Frobenius: φ_l(S)=S^l and ψ_l(S)=1+(S−1)^l. Each family commutes internally by the power law in its preferred coordinate and reduces to Frobenius modulo l. The two lift prescriptions at 2 disagree by 2(1−S), nonzero modulo 4. No ring endomorphism modulo 4 marks both S and S−1 by their naive squares. This mismatch is in the signed linear part; changing charts does not supply the real order bits in §1. This is a toy compatibility test in the sense of [Borger's commuting-lift framework](https://arxiv.org/abs/0801.1691) and the archive's [wild-chart comparison](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/fermat_habiro_mixed_etale_lifts_frobenius_rigidity_20261210.md), not an absolute shtuka.

## Exact replay

The following checks 900 mod-4 identities, 304 strict-order examples, five seed counts and all unit classes through modulus 2^16.

```js
const A=(a)=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const D=(a)=>a.slice(1).map((x,i)=>x-a[i]);
const plus=(a)=>a.slice(1).map((x,i)=>Math.max(a[i]-x,0));
const it=(f,a,n)=>{while(n--)a=f(a);return a;};
let tests=0;
for(let n of [2,4,8,16,32])for(let seed=0;seed<180;seed++){
 const a=Array.from({length:n+1},(_,i)=>(seed*617+i*97+i*i*(seed+59))%331);
 let h=a,c=(a[0]+a[n]+2*a[n/2]);
 for(let t=0;t<n;t++){c+=2*it(D,plus(h),n-1-t)[0];h=A(h);}
 if((c-h[0])%4)throw Error("defect");
 tests++;
}
for(let n=2;n<21;n++)for(let m=2;m<10;m++){
 const M=2**m,L=2*M,X=(2**n-1)*L;
 for(const [i,x] of [X-1,X+M-1].entries()){
  let a=[x,...Array.from({length:n},(_,j)=>L*2**(n-j-1))];
  while(a.length>2){if(a.some((x,j)=>j&&x>=a[j-1]))throw Error("ordered chamber");a=A(a);}
  if(A(a)[0]!==[1,M-1][i])throw Error("crossing");
 }
}
function H(out){
 let n=out.length,N=1<<n;
 const d=new Float64Array(N*n);
 for(let v=0;v<n;v++)d[(1<<v)*n+v]=1;
 for(let m=1;m<N;m++)for(let v=0;v<n;v++)if(d[m*n+v])
  for(let z=out[v]&~m;z;z&=z-1){
    const b=z&-z,j=31-Math.clz32(b);
    d[(m|b)*n+j]+=d[m*n+v];
  }
 return d.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
const circ=(n,ds)=>Array.from({length:n},(_,i)=>ds.reduce((s,x)=>s|(1<<((i+x)%n)),0));
const core=[2,8,3,5],g=circ(7,[1,2,3]),pair=Array.from({length:10},(_,i)=>{
 const a=i<7?0:i-6;let z=i<7?g[i]:0;
 for(let j=0;j<10;j++){
  const b=j<7?0:j-6;
  if(a!==b&&((core[a]>>b)&1))z|=1<<j;
 }return z;
});
const counts=[H(circ(3,[1])),H(g),H(circ(7,[1,2,4])),H([242,200,11,49,134,22,60,108]),H(pair)];
if(String(counts)!=="3,175,189,593,4151")throw Error(counts);
for(let s=1;s<=16;s++){
 const M=1<<s,U=new Set([1]), q=[1];
 for(let i=0;i<q.length;i++)for(const g of [3,175]){
  const y=q[i]*g%M;if(!U.has(y)){U.add(y);q.push(y);}
 }
 if(U.size!==M/2)throw Error("unit group");
}

const P=[];for(let i=3;i<=234361;i+=2){let ok=true;for(let q=3;q*q<=i;q+=2)if(i%q===0){ok=false;break;}if(ok)P.push(i);}
const p=P.slice(P.indexOf(113359),P.indexOf(113359)+6);
const q=P.slice(P.indexOf(234319),P.indexOf(234319)+6);
if(String(p)!=="113359,113363,113371,113381,113383,113417"||
   String(q)!=="234319,234323,234331,234341,234343,234361")throw Error("consecutiveness");
```
