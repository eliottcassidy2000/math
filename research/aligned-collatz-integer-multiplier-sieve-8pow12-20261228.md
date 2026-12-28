# Aligned 9/8 survivor pairs: exact multiplier exclusion below 8^12

**Theorem (finite range).** For the partial positive-integer map x ↦ (9x+ε)/8, ε∈{0,1} chosen to make the result integral, no two indefinitely admissible positive integers x and rx exist for integer 2≤r<8^12=68,719,476,736. This does not exclude all positive integers or all ratios.

## Reduction to carry automaton
Admissibility requires x≡0 or 7 (mod 8). If x≡0 then rx≡0, so preceding zero steps preserve the ratio. A positive indefinitely admissible integer must have arbitrarily many ε=1: an infinite all-zero tail requires divisibility by every power of 8. Thus shift to the first ε=1, with odd x and y=rx. The depth-n residue bank is
S_n={−Σ_{i=0}^{n−1} ε_i 8^i 9^{−i−1} mod 8^n}.
Each binary word is distinct (use the first differing digit). At n=12 there are 4096 residues, 2048 odd. Every possible r in [0,8^12) belongs to R={y/x mod 8^12:x∈S_12 odd,y∈S_12}; exactly 1,542,309 distinct residues.

Write y_t=r x_t−c_t. Initially c_0=0. For x digit ε, the y digit d must satisfy d≡c+rε (mod 8), d∈{0,1}. Then c'=(9c+rε−d)/8. At the first x digit ε=1, c_1=⌊r/8⌋. All subsequent paths are exactly tracked by a deduplicated set of carries, allowing every legal bit; this is an overapproximation of the physical positive-integer paths and therefore safe for exclusion.

At 70 additional steps only r=8 and r=9 remain; for r=8 c_1=1, zero keeps c=1 and one leads to c=2 (no legal successor). For r=9 c_1=1, one is immediately illegal and zero keeps c=1. Either infinite path after the first one has only zeros, impossible for positive x. Every other r in the bank dies by step 33 (additional to the first one); the sole last survivor is 24,364,310,585. The death histogram is {"12":786352,"13":382985,"14":188624,"15":92735,"16":46266,"17":22624,"18":11391,"19":5553,"20":2858,"21":1474,"22":734,"23":341,"24":180,"25":88,"26":57,"27":17,"28":13,"29":7,"30":3,"31":1,"32":1,"33":1}.

A distinct useful structural reduction, not an all-r proof: odd x and admissible y imply v_2(r) is divisible by 3. If r=8^a r_0 with r_0 odd, take a zero steps on y only to get another surviving initial value 9^a r_0 x with odd multiplier. Thus the remaining all-height question may be restricted to odd multipliers (but this raises the multiplier, not lowers it).

## Exact reproducible computation
Integer residue arithmetic is BigInt throughout. Carries use exact safe integers; the numerator and output are checked. The bound is strict, not inclusive at 8^12.

```javascript
function inv(a,M){let t=1n,u=0n,b=M;while(b){let q=a/b;[t,u]=[u,t-q*u];[a,b]=[b,a-q*b]}return (t%M+M)%M}
function bank(n){let M=1n<<BigInt(3*n),S=[0n],w=inv(9n,M);for(let i=0;i<n;i++){S=S.flatMap(a=>[a,(a-w+M)%M]);w=w*8n*inv(9n,M)%M}return [S,M]}

const n=12,[S,M]=bank(n),R=new Set;for(let x of S)if(x&1n){let a=inv(x,M);for(let y of S)R.add(Number(a*y%M))}
console.log({n,modulus:String(M),distinct:R.size});let hist={},alive=[],largest=0,deepest=[];for(let r of R){if(r<=1)continue;let c=[Math.floor(r/8)],s;for(s=1;s<=70;s++){let z=[];for(let a of c)for(let b=0;b<=1;b++){let d=(a+r*b)%8;if(d===0||d===1){let v=(9*a+r*b-d)/8;if(!Number.isSafeInteger(v)||!Number.isSafeInteger(9*a+r*b-d))throw Error("precision");z.push(v)}}c=[...new Set(z)];if(!c.length)break}if(c.length)alive.push([r,c]);else{hist[s]=(hist[s]||0)+1;if(s>largest){largest=s;deepest=[r]}else if(s===largest)deepest.push(r)}}console.log({hist,largest,deepest,alive:alive.slice(0,60),aliveCount:alive.length});
```

## Typed archive bridges
- [Two carry thresholds for aligned 9/8 sums](https://github.com/eliottcassidy2000/math/commit/69348cfee340591a5e0c1dfc9a14dfa448c1d635): residue closure and rational-value collision occur at different multiplicities; here the quotient is multiplicative and the exact sidecar is the carry.
- [9/8 spill concept](https://github.com/eliottcassidy2000/abstract-structures/commit/882aef47481bb01c90f2dc45a6411b8c7f7d96ab): retaining the integer spill is essential; a finite residue hit alone proves no positive survivor.
- [Aligned survivor primary problem](https://rstation.ai/problems/collatz/papers/409): the finite graph test targets the aligned restriction, not ordinary Collatz. Mahler-type real-average obstructions remain separate.
