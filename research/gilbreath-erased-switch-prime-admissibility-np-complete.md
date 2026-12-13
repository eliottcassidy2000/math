# Prime-wheel gluing is NP-complete even when one difference cut erases every switch

**Proved.** Given a bank of independent two-way switches whose literal gap tapes share **the entire first absolute-difference row of their gaps**, deciding whether one setting passes every prime wheel is NP-complete. More strongly, any finite CNF can be realized exactly as the admissible settings of disjoint midpoint switches; each clause gets one prime, and all other primes impose no conditions. Gaps in this construction can be very large. This is neither a bounded-gap counterexample nor a claim of unrelativized separation such as P≠NP.

This extends [Euler’s compatible-hole formulation](https://github.com/eliottcassidy2000/abstract-structures/commit/6ea386ede1549ef376c1945695b071c2aa63b280) and his [actual erased opposite-choice example](https://github.com/eliottcassidy2000/abstract-structures/commit/712df3b32854c4b77b6abbab12d7295b5407a7b3). The promotion from one conflicting bit to an arbitrary formula uses the literal erasure constraint, not merely an unconstrained residue bank.

## Physical variable: a one-cut midpoint block

Choose parameters S,t,h with even S,t and t>2h>0. The five offsets are

    S, S+t, S+2t ± 2h, S+3t, S+4t.

Only the third point is switched. The four gaps are t,t±2h,t∓2h,t; the three absolute differences are 2h,4h,2h in either case. The first and last gaps inside the block remain t, so no adjoining exterior difference notices the switch either. Put each block in its own disjoint increasing interval. In normalized gaps the common differences are divided by two, and are still equal. This is the [one-cut midpoint mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0/abstract-concepts/gilbreath-one-cut-midpoint-erasure-cube.md).

## One prime implements one OR clause

At a clause prime p, let the clause have k distinct variables, with p>4k. Reserve k private holes v=1,...,k. Use fixed offsets (anchors) to cover every other residue. For a variable in the clause, let σ in {−1,+1} be the sign of its false alternative. Require

    S + 2t + σ·2h = v mod p.

The other sign then lands at v−σ·4h. Choose h to make this a non-hole: at most k values are excluded. Substitute the requirement for S. At the four fixed block offsets S+j t, j in {0,1,3,4}, the residues are

    v + (j−2)t − σ·2h.

Each coefficient of t is invertible, so at most 4k values of t are excluded by demanding all four be non-holes. Some t remains. Blocks for variables not in this clause can put every point at residue zero by choosing S=t=h=0 there. Thus exactly the false alternative of each included variable covers its own private hole; the p-wheel passes iff at least one clause literal is true.

For distinct clause primes these congruences on S,t,h are independent. Use the Chinese remainder theorem for each parameter, allowing h>0 and arbitrarily large even t>2h in the chosen classes; choose even S in increasingly spaced disjoint blocks. Positivity and actual integer erasure now hold simultaneously for the same settings.

## Suppress every other prime, and bound the reduction size

Take C=max(p−k) common anchors after the switch blocks. At each clause prime allocate their residues to cover the entire complement of its private holes, repeating any covered residue if needed. A selected tape has exactly K=C+5n offsets. At every unassigned odd prime q<=K set every block parameter and anchor to 0 mod q. Every tape then omits residues there. All offsets are even, so 2 is automatic; primes greater than K cannot be covered by K offsets.

For a 3-CNF, choose distinct clause primes >12 of size polynomial in the number of clauses, e.g. take the first available primes by sieve (the standard polynomial bound on the nth prime suffices). Then K is polynomial. The modulus product through K has polynomial bit length (even the bound K log K suffices); gaps, translations and anchor positions can be chosen by adding only polynomially many multiples of twice that product. The reduction is therefore polynomial in the formula size. A satisfying switch setting verifies in polynomial time by testing primes up to the number of selected offsets. The input class can be given as explicit template blocks and anchors, so the erasure restriction is syntactically checkable; the NP claim does not hide a promise verifier for arbitrary banks.

The correspondence is exact on **every** assignment, not just on existence. Counting admissible settings in that template is consequently #P-complete under the usual parsimonious reduction from #3SAT. The arithmetic cut is where the complexity lives: the dynamics sees only one first-difference state. None of this asserts that modulus-compatible settings occur as consecutive primes, or that the same encoding fits a fixed raw-gap cap.

Checked the CRT layout, literal erasure and all admissible settings on 2688 assignments from 90 seeded small 3-CNF instances.

```js
function makeBank(n,C) {
 const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
 const M=[];for(let p=Math.max(17,4*Math.max(...C.map(c=>c.length))+1);M.length<C.length;p++)if(prime(p))M.push(p);
 const c=Math.max(...M.map((p,j)=>p-C[j].length)), K=c+5*n;
 const P=Array.from({length:K-2},(_,i)=>i+3).filter(prime);
 const residue=(x,p)=>(x%p+p)%p;
 const specs=P.map(p=>{
  const j=M.indexOf(p), clause=j<0?[]:C[j], k=clause.length;
  const covered=Array.from({length:p},(_,r)=>r).filter(r=>r===0||r>k);
  const S=[],T=[],H=[];
  for(let i=1;i<=n;i++){
   const at=clause.findIndex(z=>Math.abs(z)===i);
   if(at<0){S.push(0);T.push(0);H.push(0);continue;}
   const v=at+1,sigma=clause[at]>0?-1:1;
   const h=Array.from({length:p},(_,a)=>a).find(h=>covered.includes(residue(v-4*sigma*h,p)));
   const t=Array.from({length:p},(_,a)=>a).find(t=>[0,1,3,4].every(b=>covered.includes(residue(v+(b-2)*t-2*sigma*h,p))));
   if(t===undefined)throw Error("ports");
   S.push(residue(v-2*t-2*sigma*h,p));T.push(t);H.push(h);
  }
  return {p,S,T,H,anchors:Array.from({length:c},(_,i)=>j<0?0:covered[i%covered.length])};
 });
 const Q=P.reduce((a,p)=>a*BigInt(p),1n);
 const basis=P.map(p=>{const q=Q/BigInt(p); const k=Array.from({length:p},(_,i)=>i).find(i=>(BigInt(i)*q)%BigInt(p)===1n);return BigInt(k)*q;});
 const crt=f=>specs.reduce((a,p,i)=>a+BigInt(f(p,i))*basis[i],0n)%Q;
 const even=(a)=>a%2n?a+Q:a;
 let right=-1n;const B=[],blocks=[];
 for(let j=0;j<n;j++){
  let L=even(crt(x=>x.S[j]));while(L<=right)L+=2n*Q;
  const t=even(crt(x=>x.T[j]))+6n*Q,h=crt(x=>x.H[j])+Q;
  if(t<2n*(h+1n))throw Error("positive");
  blocks.push([L,L+t,L+2n*t-2n*h,L+2n*t+2n*h,L+3n*t,L+4n*t]);
  right=L+4n*t;
 }
 for(let j=0;j<c;j++){let a=even(crt(x=>x.anchors[j]));while(a<=right)a+=2n*Q;B.push(a);right=a;}
 return {P,M,K,offsets:bits=>blocks.flatMap((b,i)=>[b[0],b[1],b[2+(bits>>i&1)],b[4],b[5]]).concat(B)};
}
```

## Alternating games with no surviving integer state

For each fixed k, give the two players alternating blocks of switch bits and let the first player win on admissibility or on inadmissibility, with that polarity specified in the instance. The k-round game starting existentially is Σ_k^P-complete. Membership is evaluation of the quantified polynomial-time residue predicate. For hardness take any k-alternating polynomial-time verifier. If the last block is existential, Tseitin-encode its acceptance by a CNF and append the auxiliary bits to that last block; some auxiliary completion satisfies the CNF iff it accepts. Compile that CNF and use admissibility as the payoff. If the last block is universal, Tseitin-encode rejection instead and append the auxiliary bits to the last universal block; every auxiliary completion fails the CNF iff the verifier accepts. Use inadmissibility as the payoff. The whole first difference row is again independent of all choices. This realizes each level without assuming or proving that the levels are distinct.
