# The marked multiplication wedge gives a factoring witness, not a hierarchy separator

Start from the [odd modular one-eighth multiplication wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) and the [determinant-one continuant moves in the frieze atlas](https://github.com/eliottcassidy2000/math/blob/3d6b63fb2700a4fdabced04416b1d60d038b2ed8/05-knowledge/results/level11_simplex56_frieze_jacobian_20261206/README.md). The exact bridge is a marked zero-product pair with difference one. It is not a consequence of a similarity between the two drawings.

## The weaker sign-folded wedge can recover a signed read locally

Let N be odd and let f(t)=min(r,N−r) for r the least nonnegative residue of t mod N. Keep the labeled wedge of the function W(x,y)=f(xy); the older signed wedge keeps the full product of the canonical input representatives, so this is an extra forgetful map. Each W query is available from the wedge by centering the two input coordinates, sorting, and using the known zero row or column if needed.

Read a=W(x,y). If a=0 there is no ambiguity. Otherwise the two signed candidates for xy are a and −a. The adjacent read W(x+1,y) distinguishes them, because f(y+a)=f(y−a) would imply 2a=0 or 2y=0 in Z/N. Both contradict a≠0 at odd N. Likewise any diagonal square sign can be recovered using one adjacent **diagonal** entry: f((u+ε)²)=f(u²+2εu+1), ε=±1. Choose the neighbor so 2εu+1≠0, which is always possible since the two candidate shifts sum to 2. Then the same two-value argument applies. The adjacency is a marked read, not an assertion about an unlabeled multiset of wedge values.

## Factoring equivalent to finding a nontrivial marked diagonal address

Find u≠±1 with u²=1 mod N. Take the representative up to the global sign, so 1<u≤(N−1)/2. Because N is odd, each exact prime-power component of N divides exactly one of u−1 and u+1. Thus
```
N=A B,  A=gcd(u−1,N), B=gcd(u+1,N),  A,B>1, gcd(A,B)=1.
```
Conversely every unordered coprime split of N gives exactly one such normalized u by CRT. There are 2^(ω(N)−1)−1 addresses, where ω counts distinct prime factors. Put e=(u+1)/2 modulo N. Then e(e−1)=0 and the literal named frame
```
[ 1  e−1 ]
[ 1   e  ]
```
has determinant one. It is L(1)U(e−1), a word in the determinant-one transvections of the marked continuant chart. The frame alone exists for every e. It is the **additional** zero-product condition and nontriviality that encode a factorization. The frame is a modular local patch, not a positive or periodic Conway–Coxeter frieze.

Prime powers have no nontrivial address despite potentially being composite. Given an address search oracle on odd non-prime-powers, factor recursively after removing powers of two and using primality and exact perfect-power tests. Perfect powers can be reduced to their bases; the recursion has polynomial bit complexity apart from the oracle. Conversely a factorization supplies an address by CRT. So the promise search and factoring are polynomial-time Turing equivalent. Merely deciding whether the address exists is easy by primality and perfect-power tests. Searching an explicit table costs time in N rather than in the bit length of N. The sign filter matters: N=13 has folded diagonal value 1 at u=5 because 5²=−1, yet no split. These are certificate equivalences, not a factoring algorithm.

## Neither the addition–multiplication bridge nor the oracle creates a PH level

For the bounded-prime-factor **language** ask whether N has a prime factor ≤B. A divisor within the bound certifies yes; for no provide the entire prime factorization, check the bounded product and test each factor by [Agrawal–Kayal–Saxena](https://annals.math.princeton.edu/2004/160-2/p12). Thus this language is in NP∩coNP. Factoring itself is a search task. The integer addition in the frame (two entries differ by one) and multiplication in the wedge (their product is zero) coexist in the same deterministic witness test. They are not existential/universal alternation.

More generally, if A belongs to NP∩coNP, every polynomial deterministic oracle transcript has certificates for both yes and no answers to queries. Guess and verify the full transcript with a certificate for the required outcome. Therefore P^A is contained in NP∩coNP. In a quantified predicate for Σ_k^P or Π_k^P relative to A, k≥1, use the NP or coNP description of that predicate matching its last block and merge the two equal quantifiers. This proves lowness at each positive level: the relative and unrelativized levels agree. It says neither that the bounded-factor language is already in P nor that the hierarchy collapses or does not collapse. The [archived arithmetic-complexity path coefficient reduction](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/chanpak_normalized_vnp_3sat_20261207/NORMALIZED.md) concerns VP/VNP and cannot replace this Boolean quantifier argument.

For the parallel absolute-shtuka program, the usable analogy is **frame plus arithmetic condition**, not a transport theorem: the local SL₂ patch makes a marked CRT witness easy to check once supplied, but does not find it or build a common integral chart. The [actual level-11 frieze](https://github.com/eliottcassidy2000/math/blob/3d6b63fb2700a4fdabced04416b1d60d038b2ed8/05-knowledge/results/level11_simplex56_frieze_jacobian_20261206/README.md) even provides noncommuting additive frieze and Frobenius transports; a shared determinant constraint does not identify their meanings or their order. The intended MC3 label has not been identified with a specific statement in this note.

Replay for all odd N from 3 to 301: 1,128,844 neighbor checks, 290 diagonal orientation checks, 93 split addresses and 47 false signless addresses.

```js
const mod=(x,n)=>(x%n+n)%n, fold=(x,n)=>{let r=mod(x,n);return Math.min(r,n-r);};
const gcd=(a,b)=>{a=Math.abs(a);while(b)[a,b]=[b,a%b];return a;};
function omega(n){let k=0;for(let p=2;p*p<=n;p++)if(n%p===0){k++;while(n%p===0)n/=p;}return k+(n>1);}
let neighbor=0,diagonal=0,splits=0,nonsquareSign=0;
for(let n=3;n<=301;n+=2){
 let roots=0;const k=(n-1)/2;
 const W=(x,y)=>fold(fold(x,n)*fold(y,n),n);
 for(let y=1;y<=k;y++)for(let x=1;x<=k;x++){
   const a=W(x,y);if(!a)continue;const b=W(x+1,y);
   const yes=fold(y+a,n)===b,no=fold(y-a,n)===b;
   if(yes===no||mod(yes?a:-a,n)!==mod(x*y,n))throw Error('neighbor');neighbor++;
 }
 for(let u=1;u<=k;u++){
   if(W(u,u)!==1)continue;
   const x=u===k?u-1:u+1,h=2*(x-u)*u+1,b=W(x,x);
   const yes=fold(h+1,n)===b,no=fold(h-1,n)===b;
   if(yes===no||mod(u*u,n)!==(yes?1:n-1))throw Error('diagonal');diagonal++;
   if(!yes){nonsquareSign++;continue;}
   if(u===1)continue;roots++;
   const a=gcd(u-1,n),c=gcd(u+1,n),e=mod((u+1)*((n+1)/2),n);
   if(a<=1||c<=1||a*c!==n||gcd(a,c)!==1||mod(e*e-e,n))throw Error('split');splits++;
 }
 if(roots!==2**(omega(n)-1)-1)throw Error('count');
}
console.log({neighbor,diagonal,splits,nonsquareSign});
```
