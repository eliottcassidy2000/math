# Fixed extra time in the odd-power Collatz bank: the full polynomial gain

Extends the [log-free one-extra-step bank](https://github.com/eliottcassidy2000/math/commit/da11d2bae86d314ea28a8fd5830a5ef59f975202). Fix the number s≥0 of extra shortcut steps. Keep q=v₂(a+1), D=2^q, P=3^q, and j least with D·2^j>P. Put m=j+s, and let R be the largest nonnegative integer with 3^R P<D·2^m. For sufficiently large q (in particular m≤q), the minimum fixed bank of positive odd exponents guaranteeing first drop by q+m for every sufficiently large base of depth q has order

    Θ_s(2^j / j^R).

Constants are allowed to depend on s, not on q. The R=0 case has exact bank 2^(j−1). In particular **two extra steps first make the linear saving uniform over all rungs**, but cannot yield a quadratic saving: 4P<D·2^(j+2)<8P, so R=1 always. A quadratic saving first becomes possible at three extra steps (where the rung permits R=2), and is guaranteed by four. This is only a finite first drop of the sampled powers.

## Necessary size, first-hit count, and the two-extra exact refinement

An odd power x=Du−1 has q compulsory odd branches, with spill y=Pu−1 even. After t more branches containing r odd steps the coefficient of x is 3^r P/(D·2^t), and its affine constant is nonnegative. For sufficiently large x in every one of the finitely many parity cylinders, the first drop is exactly the first strict coefficient crossing. In particular no first hit can use more than R odd branches before the hit. All first hits happen at t≥j, so each successful parity prefix has at most s unconstrained trailing bits. Summing binom(t−1,r) over j≤t≤m and 0≤r≤R gives O_s(j^R) successful classes; the first tail bit is even. Each exponent class covers at most this many base marks in a group of order 2^(m−1). Conversely all words of length m with first bit even and exactly R odd bits succeed for sufficiently large x, so the good-set size has order j^R.

More exactly, let L_r be the first tail time with D·2^(L_r)>3^r P. The success event is the union, over 0≤r≤R, of prefixes of length L_r with at most r odd bits. Indeed a first coefficient hit with r odds must occur at or after L_r, and the prefix at L_r then has at most r odds and already hits by that time. Conversely every such prefix crosses. Thus the leading good-class count mod 2^m is 2^(m−L_R) binom(L_R−1,R) + O_s(j^(R−1)) when R≥1. Terms where fewer odds occur at L_R or where an earlier r<R prefix hits contribute only the stated lower order.

At s=2 put L=L_1∈{j+1,j+2}. The event already stabilizes at time L, and modulo 2^L it has exactly j−1+2^(L−j) odd exponent classes: the fastest prefix contributes 2^(L−j) lifts, and each position e=1,…,j−1 for the single odd tail step contributes one more. Positions e≥j have already hit with the all-even prefix of length j. This recovers the correct first-hit event even if the later endpoint has risen again.

## Matching bank construction: where it gets all R factors

Use the reference base D−1 and exponent modulus M=2^m. When m≤q, the binomial expansion for odd k gives (D−1)^k≡Dk−1 mod D M. Hence y≡Pk−1 mod M and the reference all-even class is k₀=P^(−1). For a tail with exactly R odd branches at zero-based positions e₁<⋯<e_R, solving the elementary affine parity congruence gives

    k/k₀ ≡ 1 − Σ_i 2^(e_i)/3^i  (mod M).

In detail its numerator after m steps is 3^R y+Σ_i 3^(R−i)2^(e_i); division by 2^m forces the displayed residue. This residue realizes the prescribed itinerary: modulo 2 fixes the first bit, and dividing the corresponding affine step then repeats the same parity check. The first bit is even by taking e₁≥1.

Now use only positions e≥ceil(m/2), where the product of any two powers 2^e is zero mod M. Split these positions into R consecutive coordinate blocks of sizes differing by at most one. Choose exactly one e_i from each block in increasing order. For those words the good ratio has the exact factorization

    k/k₀ = Π_i (1−2^(e_i)/3^i)  (mod M).

For each such coordinate e in block i put s_e=1−2^e/3^i; fill any unused shells 1≤e<m with s_e=1+2^e. Each has v₂(s_e−1)=e. The product of chosen distinct coordinates gives a unique binary address of every odd unit modulo M: cancel common factors, then reduce mod 2^(e+1) for the first differing coordinate. Thus all products of one move in each of the R blocks are literally in the good ratio set. The identity is also good.

### Cover with exactly one move per block, except for a negligible fallback

For a binary block of length n, and fixed R, there is a bank of density O_R(1/n) such that all but O_R(n^(−R)) of words reduce into the bank by deleting exactly one 1. Here is a proof. From m' remaining coordinates take a piece of floor(δm'), δ=1/(2R+4), stopping when this size is below 3. Use the largest nonzero h-bit label bank that fits in that piece (h≥2). In each piece choose target syndromes 0 and 1. For a word with nonzero syndrome try deleting the bit with that label (target 0); for zero syndrome try deleting the bit labeled 1 (target 1). In either case the correcting coordinate is a fair bit conditional on the syndrome, because all other labels span the syndrome space. Hence the failure probability is 1/2 under the uniform binary word, independently between pieces. Select all words with target syndrome in a piece whose earlier pieces failed. Any word with a successful piece reaches this bank by one deletion.

If m'_i is remaining size at step i then m'_i≥(1−δ)^i n, while target density in the piece is at most 4/(δm'_i). The sum of the weighted densities is O_R(1/n) by a geometric series. After t pieces the remaining size is bounded in terms of R, so the failure density 2^(−t) is O_R(n^(−p)) for p=log(2)/[−log(1−δ)]>R. This last strict inequality follows from (1−δ)^R≥1−Rδ>1/2.

Take the product of the R block banks in the binary addresses of the odd unit group; the other shells are free. For every address that succeeds in all R blocks, delete one bit per block to reach that bank; the corresponding factor in the group is a valid good ratio by the exact product identity. There are at most O_R(m^(−R)) exceptional addresses by the union bound; add those addresses themselves, using the identity move. The resulting translate cover has density O_s(j^(−R)). To obtain an exponent bank use k₀/b for each bank address b, exactly as in the one-step construction. This proves the matching bound, without treating the group law as XOR or assuming independent power trajectories.

## Replay and links

The first-hit formula and exact two-extra count are checked on 43,596 residue lifts. The multiplicative factors are separately checked against 5,980 exact parity words and actual drops on large representatives.

```js
function first(D,P){let j=0;while((D<<BigInt(j))<=P)j++;return j;}
function check(){
let count=0,products=0;
const run=(x,m)=>{let y=x;for(let i=1;i<=m;i++){y=y&1n?(3n*y+1n)/2n:y/2n;if(y<x)return true;}return false;};
for(let q=2;q<=14;q++){const D=1n<<BigInt(q),P=3n**BigInt(q),j=first(D,P);
 for(let s=0;s<=5;s++){const m=j+s,M=1n<<BigInt(m);let hit=0;
  for(let u=1n;u<M;u+=2n){let x=D*(u+M*M*M)-1n,y=(x+1n)*P/D-1n,odd=0,yes=false;
   for(let t=1;t<=m;t++){if(y&1n){odd++;y=(3n*y+1n)/2n;}else y/=2n;
     if((D<<BigInt(t))>P*3n**BigInt(odd))yes=true;
   }
   if(yes!==run(x,q+m))throw Error('first-hit mismatch');hit+=+yes;count++;
  }
 if(s===2){let l=first(D,3n*P),exp=(j-1+(1<<(l-j)))*(1<<(m-l));if(hit!==exp)throw Error('two-extra size '+[q,s,hit,exp]);}
 }
}
for(let q=25;q<=110;q++){const D=1n<<BigInt(q),P=3n**BigInt(q),j=first(D,P);
 for(let slack=1;slack<=7;slack++){
 const m=j+slack;if(m>q)continue;const M=1n<<BigInt(m);let R=0;
 while(D*M>P*3n**BigInt(R+1))R++;
 if(!R)continue;
 const inv3=(M%3n===1n?(2n*M+1n):(M+1n))/3n;
 const invP=inv3**BigInt(q)%M;
 const start=Math.ceil(m/2),len=Math.floor((m-start)/R);
 for(let l=0;l<len;l++){
  let prod=1n,y=0n,E=[];
  for(let i=1;i<=R;i++){const e=start+(i-1)*len+l;E.push(e);
   const z=(1n<<BigInt(e))*inv3**BigInt(i)%M;prod=(prod*(1n-z)+M*M)%M;y-=z;}
  if(prod!==(1n+y+M*BigInt(R+1))%M)throw Error('factorization');
  const k=prod*invP%M;
  const x=D*(k+M*M*M)-1n;
  let w=(x+1n)*P/D-1n;
  for(let t=0;t<m;t++){if(Boolean(w&1n)!==E.includes(t))throw Error('wrong word');w=w&1n?(3n*w+1n)/2n:w/2n;}
  if(!run(x,q+m))throw Error('missed drop');
  products++;
 }
 }
}
return {count,products};
}
console.log(check());
```

- [Synchronized final-bit threshold](https://github.com/eliottcassidy2000/each-problem/commit/4860bd32ec855b9f27efcff9ab3f237085827055) is the individual-cylinder analog of the coefficient crossing used here.
- [Lattice record prefactor](https://github.com/eliottcassidy2000/each-problem/commit/461a65ec0d5fc9409209150b887168080a073c87) distinguishes counting address candidates from an orbit theorem; the present prefix count is likewise finite.
- [Finite-cap window repairs](https://github.com/eliottcassidy2000/each-problem/commit/6c0f30f2b5cc5774cf0ae18c6f9850cedcbb9226) change only marked positions; here disjoint upper-half positions make the multi-move correction factor exactly.
