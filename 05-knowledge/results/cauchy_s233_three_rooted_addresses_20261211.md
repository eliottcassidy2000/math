# Three addresses on one rooted tournament: a dyadic coset and a ternary Cantor constraint

2026-12-11. The S233 strong rooted selector simultaneously realizes its end-count, its start-count, and its ordered two-path response with **complete mixed-modulus criteria** at every sufficiently large exact order. Away from 3 the odd residues of all three coordinates are free. At powers of 3 the third coordinate has an exact binary-digit obstruction, not merely the linear compatibility between the two endpoints. At 2 the third coordinate is free on an explicit coset after fixing both ends and the forced ternary digits.

## 1. The three actual counts

Use [S233](session233_composition_20261109/endpoint/PROOF.md). The deletion base A has vertices 0,1,…,m+1 and all forward arcs except (m+1)→0. Add x with i→x for interior bits eps_i=1, and x→i otherwise, including both boundary vertices. Let E be the end-count at x, S the start-count, and B the number of ordered spanning two-path covers whose first path starts at x, with the second path allowed empty. Put R=2^m+1−S. Then
\[
 E=\sum_i\epsilon_i2^{i-1},\qquad R=\sum_i\epsilon_i2^{m-i},\qquad
 B=K_m-\sum_i\epsilon_i W_i,
\]
where W_i=2^(m+1−i)+2^i·3^(m−i)−[i=1] and K_m is the response at the all-zero selector. S233 gives the response linearity: either the first path is the singleton x, or deleting its first vertex gives a base two-path cover starting at one of x's outneighbors. For the interior base weight W_i, if the backward arc is unused, all later vertices may be assigned to either path. The only invalid forward-only cover uses the missing forward arc as the entire second path, possible just at i=1. If the backward arc lies in the first or second path, respectively, each vertex j<i has two choices and each j>i has three choices (the two sides of that arc and the other path). This gives two equal terms 2^(i−1)3^(m−i). For the base endpoints the corresponding weights are 2^(m+1)−1 at 0 and 2^m+1 at m+1. Together with H(A)=1+2^m this gives K_m explicitly as their sum plus the interior weights.

The convenient third odd register is
\[
 C=K_m-B-2R+\epsilon_1=\sum_i\epsilon_i\,2^i3^{m-i}.
\]
This uses the actual response B, not a new hypothetical invariant. At any nonzero selector the rooted tournament is strong, with trivial root stabilizer by the score-class argument of S233. We enforce nonzero by one spare middle bit.

## 2. Exact compatibility rules

Fix a low block of a≥1 bits using E mod 2^a, and a high block of b≥1 bits using R mod 2^b (equivalently S mod 2^b). Prescribe also B mod 2^c, c≥0, and prescribe E,R,B modulo an odd M=3^k M₀ with 3∤M₀. For any sufficiently large m, the following are necessary and sufficient after inserting the **actual** residue K_m.

1. If k>0, the odd endpoint readings must satisfy R≡2^(m−1)E mod 3.
2. Compute C mod 3^k from the prescribed E,R,B and eps₁ (the formula uses only R and B). The top k bits of the selector, read from the highest index, must solve
\[
       C/2^m\equiv\sum_{j=0}^{k-1}\epsilon_{m-j}(3/2)^j\pmod{3^k}.
\]
Read these bits successively modulo 3, subtract and divide by 3/2, and continue at one lower precision. Reject if a digit would have to be 2, or if a forced digit conflicts with the already fixed top b bits. This is an exact injective encoding of the k bits; conditioned on the high block, exactly 2^max(k−b,0) residues of C mod 3^k are possible. There are **no** odd constraints at M₀. If k=0, this step is vacuous.
3. Write h=max(b,k), count both pinned blocks (of lengths a,h), and let B_pin be the value calculated by putting all other bits at zero. Put nu=min(a,h)+1. Necessarily B≡B_pin mod 2^min(c,nu), and this is the only remaining dyadic response restriction.

These tests do not assume the prescribed endpoints are compatible with an absolute Hamilton count; no such count is prescribed.

## 3. Constructing every allowed triple at fixed length

For i≥2 away from the central equality i=m+1−i, the two summands of W_i have different dyadic valuations, so v₂(W_i)=min(i,m+1−i). At equality the valuation is at least that minimum. Reserve bits i≤ell=max(a,c−1) and the last r=max(h,c−1) bits, with m large enough that the reserved ends do not meet. For each v=nu,…,c−1 select one still-free position of valuation v, all on the side with the shorter pinned block (i=v on the left, or m+1−i=v on the right). Give these positions their binary values by successive division by two; their coefficients have odd units on the diagonal. Remaining reserved bits may be zero. This attains the permitted response coset, without disturbing the pinned endpoint bits or the forced ternary bits. In particular simply increasing the middle width cannot change the lower invariant bits of B.

Every position in the surviving middle contributes zero to the dyadic readings and to C mod 3^k. To program its **odd** readings use a column
\[
  v_i=(2^{i-1},2^{m-i},2^i3^{m-i})
\]
in (E,R,C). Three adjacent columns with i≥2 and i+2≤m have determinant
\[
 \det(v_i,v_{i+1},v_{i+2})=2^{m+i-1}3^{m-i-1}.
\]
This follows by writing the row ratios as 2,1/2,2/3 and taking their Vandermonde over the rationals before simplifying. Hence they span all triples mod M₀. In the 3^k component the third row is already zero, while the adjacent two-row determinant is −3·2^(m−2) and a row entry is a unit. The first two rows therefore span exactly the one required mod-3 congruence class difference, with no constraints at higher powers. CRT independently combines the column coefficients in these two rings. The pinned contributions and the spare bit all obey the homogeneous endpoint rule mod 3, so the residual target has the same compatibility.

To implement coefficients using actual bits, let L be a common multiple of the period of 2 modulo M and the period of 3 modulo M₀, and take L≥3. Repeat the three-column block on M−1 disjoint sets of positions shifted by multiples of L, all inside the surviving middle. The columns agree modulo M₀, and mod 3^k the third is zero and the first two entries agree with their repetitions. Turn on exactly the number of copies prescribed by the coefficient in {0,…,M−1} for each column. Reserve one separate middle bit equal to 1 for strongness, subtracting its contribution before solving. For M>1 it suffices to have m≥ell+r+(M−2)L+4. For M=1 a single spare middle position suffices. This proves an exact-order theorem, without changing any chosen end digits. The number of vertices is m+3.

## 4. Linear middle length: no multiplicative-order factor

The periodic-copy construction above is not needed for the size bound. This extends [Heraclitus's two-endpoint expansion](heraclitus_tournament_rooted_crt_linear_middle_20261211.md) to the third address. After the reserved ends and dyadic repairs, let G be the residual group of odd target differences from §3, of size n_G. **Every** block of three consecutive remaining positions generates G in the same way, with generators that can change from block to block. Write D=M³/n_G. The surjection from (Z/M)³ given by any current generator triple makes the preimage A of a reachable set F have size D|F|. Addition of the three positive coordinate basis vectors projects to allowed one-bit additions. When |F|≤n_G/2, discrete Loomis–Whitney gives some coordinate projection of A of size at least |A|^(2/3). At most |A|/M of those lines are full; all other occupied lines gain at least one point by cyclic shift. Thus one block adds at least
\[
 \delta D^{-1/3}|F|^{2/3},\qquad \delta=1-2^{-1/3}.
\]
For larger F use the complement: forward directed boundary size of a translation is identical for a set and its complement, so replace |F| by n_G−|F|. Group all steps by dyadic ranges for the smaller size. A range with size between 2^j and 2^(j+1) needs at most 1+2 D^(1/3)2^(j/3)/delta blocks, whether growing or shrinking. Summing both geometric series costs O(D^(1/3)n_G^(1/3)+log n_G)=O(M) blocks, with an absolute constant. The bound is constructive by retaining a predecessor for each reached element as a group step finishes. A pinned bit in a distinct free middle position still ensures strongness. Thus the exact-order theorem only needs **O(a+max(b,k)+c+M)** vertices. No information from an infinite orbit is used.

## 5. Transfers and limitations

The [binary endpoint reciprocity archive](https://github.com/eliottcassidy2000/math/commit/64fe099b1b049c9c95cd311db310fddb492e2f9f) suggested using the reversed endpoint rather than a second unstructured integer. The [two-path vertex-gluing calculus](https://github.com/eliottcassidy2000/math/commit/88b91f2f86576317d45b79dc26cf1e9cf1ddfa2a) separates the ordered path placements and supplies a sanity check against missing the empty second path. The [presence-cube additive rigidity](https://github.com/eliottcassidy2000/math/commit/b52e250ee95e42b53ca703393ed42e03ae3f5b51) warns against replacing this linear rooted response with the quadratic/full path count. The [marked one-arc endpoint-product exchange](https://github.com/eliottcassidy2000/math/commit/c3f8adfd20bcf10dc560cb991eb72fa91598226c) points to a concrete next test: carry the exact response cosets through a genuine fixed-Hamilton-gap splice and check which residues survive. This would address a needed marked interface in the Chan–Pak path-count route. None of the present results computes a full Hamilton total from either rooted count, gives arbitrary Collatz orbit tails, or identifies an ordinary A000568 vertex from these three observables.

The prime-3 exceptional rule is **not** the rank of the integer lattice generated by the columns. That rank sees 3-adic multiples from the leading columns, but using one actual binary bit in each ternary layer is precisely what produces the missing-digit set. Conversely the lattice *does* give all odd residue data away from 3 once one uses the distant periodic repeats.

## Replay (Node JS)

Subset DP independently counts 119 actual rooted two-path responses; the other checks include the three-row determinants, ternary cardinalities through depth 10, and the residual CRT column image for odd composite moduli.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
const ix=n=>Array.from({length:n},(_,i)=>i), P=(a,b)=>BigInt(a)**BigInt(b);
const mmod=(x,M)=>((x%M)+M)%M;
const w=(m,i)=>P(2,m+1-i)+P(2,i)*P(3,m-i)-(i===1?1n:0n);
const WW=(m,i)=>P(2,i)*P(3,m-i);
const col=(m,i)=>[P(2,i-1),P(2,m-i),WW(m,i)];
const det=([u,v,w])=>u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);
for(let m=5;m<=30;m++)for(let i=2;i<=m-2;i++)
 ok(det([col(m,i),col(m,i+1),col(m,i+2)])===P(2,m+i-1)*P(3,m-i-1),"det");
for(let k=1;k<=10;k++){
 const m=k+5, S=new Set();
 for(let b=0;b<2**k;b++){
  let c=0n;for(let j=0;j<k;j++)if((b>>j)&1)c+=WW(m,m-j);
  S.add(String(c%P(3,k)));
 }
 ok(S.size===2**k,"ternary cardinality");
}
function cover(A,v){
 const n=A.length, N=2**n, starts=ix(N).map(()=>Array(n).fill(0));
 for(let i=0;i<n;i++)starts[1<<i][i]=1;
 const H=Array(N).fill(0);H[0]=1;
 for(let S=1;S<N;S++)for(let i=0;i<n;i++)if(S>>i&1){
   const R=S^(1<<i);if(R)for(let j=0;j<n;j++)if(R>>j&1 && A[i][j])starts[S][i]+=starts[R][j];
   H[S]+=starts[S][i];
 }
 return ix(N).reduce((t,S)=>t+starts[S][v]*H[(N-1)^S],0);
}
let checks=0;
for(let m=2;m<=6;m++){
 let A=ix(m+2).map(i=>ix(m+2).map(j=>i===m+1&&j===0?1:i===0&&j===m+1?0:Number(i<j)));
 const ws=ix(m).map(i=>w(m,i+1));
 ok(BigInt(cover(A,0))===P(2,m+1)-1n,"left");ok(BigInt(cover(A,m+1))===P(2,m)+1n,"right");
 for(let i=1;i<=m;i++)ok(BigInt(cover(A,i))===ws[i-1],"inner");
 const K=1n+P(2,m)+(P(2,m+1)-1n)+(P(2,m)+1n)+ws.reduce((a,b)=>a+b,0n);
 for(let b=1;b<2**m;b++){
  const B=A.map((row,i)=>[...row,i>=1&&i<=m?Number((b>>(i-1))&1):0]);
  B.push([...B.map(row=>1-row[m+2]),0]);
  let t=K;for(let i=1;i<=m;i++)if((b>>(i-1))&1)t-=w(m,i);
  ok(BigInt(cover(B,m+2))===t,"literal root cover");checks++;
 }
}
for(const M of [5,7,9,15,25,45]){
 const k=M%9===0?2:M%3===0?1:0, m=17,i=m-k-5,n=BigInt(M);
 const V=[col(m,i),col(m,i+1),col(m,i+2)].map(x=>x.map(y=>Number(y%n)));
 const set=new Set();
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++){
   const x=ix(3).map(j=>(a*V[0][j]+b*V[1][j]+c*V[2][j])%M);
   ok(!k || x[2]%3**k===0,"val 3");
   ok(!k || (x[1]-Number(P(2,m-1)%3n)*x[0])%3===0,"endpoint compatibility");
   set.add(x.join());
 }
 ok(set.size===M**3/(k?3**(k+1):1),"mixed odd image");
}
console.log("direct ordered two-path covers:",checks,"; ternary, determinant and mixed odd images verified");
```
