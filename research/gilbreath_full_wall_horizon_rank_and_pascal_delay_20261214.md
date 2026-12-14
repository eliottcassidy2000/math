# All wall times versus dyadic samples: exact full-horizon rank N−2

Use the [fixed lower-chart Rule 90 lift](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md) and its [dyadic shell rank](https://github.com/eliottcassidy2000/math/blob/708fc641652e69685dbe8dfff31bbbb278fe566d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md), together with [positive integer chart realization](https://github.com/eliottcassidy2000/math/blob/1d1a61d642e92dcad9b6e314a914597966b99151/research/weil_gilbreath_tensor_transport_exact_census_realized_integer_charts_20261214.md). The price of supplying *all* wall times, not just separated dyadic samples, is linear at the very first interior-sensitive precision.

## Earliest time and the parity diagonal

A sign at gate (t,i) goes into wall bit at time n with coefficient binom(n−t−1,i) mod 2. Its first influence is time ell=t+1+i. Fix H=4 and the entire lower chart of the actual prime-gap array. The wall column is odd and hence does not mark. Divide the even interior initial gaps by 2 and let b_i denote their parity, indexed i>=1. A gate is active exactly when its output divided by 2 is odd. Its value at (t,i) is the (t+1)-fold binary first difference of b, since orientation does not affect parity. Thus an entire first-influence diagonal ell is empty iff b_1,...,b_ell are all equal: the diagonal conditions start with b_(ell−1)+b_ell=0, then b_(ell−2)+b_ell=0, and continue downward. At each step all the known suffix bits are equal, so the Pascal row sum 0 mod 2 and the leading coefficient 1 force the newly reached bit to equal them. The converse is immediate.

For the primes, the first interior half-gaps are 1,1,2, so **every first-influence diagonal ell>=3 has an active gate**, at every horizon. One chosen active gate per ell gives a unit triangular matrix in the ordered wall times 3,...,N. The earlier coordinates cannot see any mark. Thus the rank, also the exact minimum number of XOR sign queries given the initial high bits, is max(0,N−2). This is a theorem for the actual prime *lower chart*, not an estimate on prime sign distribution. Its rigorous observer lower bound is against all compatible completions, not only prime completions. In contrast, the dyadic samples read one accumulated shell parity and have only logarithmically many targets.

The freedom is not merely symbolic if allowing unanchored positive integer gap tapes. Any choices at the half-modulus gates, with the other lower-compatible orientations pinned, can be realized while keeping the same entire lower chart and the initial residues modulo 8. Compute signed residues mod 8 forwards with those orientations; then realize them backwards. Choose a positive apex in its residue class, integrate each row from its left endpoint with the chosen signs and the next row's positive heights, and add a sufficiently large multiple of 8 to the whole integrated row. This gives strictly positive coordinates and absolute differences with the declared signs. The signs and residues need no longer come from consecutive primes or have left gap exactly 1. It shows exactly why retaining the prime anchor matters.

## Same leading time: a binary rank recursion at every deadline

The entire binary response series of one marked gate is x^ell/(1+x)^(i+1). This is the binomial series in characteristic two. For two gates at the same ell, their XOR first appears at ell+2^v, where v=v_2(i−j): factor the two unit rational functions, use (1+x)^(2^v)=1+x^(2^v), and note the remaining exponent is odd. So depth at which you tell the gates apart is itself an exact dyadic address.

For a set S of addresses sharing ell, let R_L(S) be their joint rank during the first L times starting at ell. Strip x^ell/(1+x) and change z=x/(1+x), an invertible substitution preserving truncation rank. Columns become (1+z)^i mod z^L. If B is the largest power of 2 at most L, let A be the set of residues mod B attained in S, and D the residues attained both with the B-bit off and with it on. Then

    R_0(S)=0,   R_L(S)=|A|+R_(L−B)(D).

Indeed for degrees <B the columns of (1+z)^a with a<B form a triangular basis. The two representatives above the same a differ by z^B(1+z)^a; these differences span the kernel of the first B observations, up to degree L−1. Higher bits do not affect the truncation. There is a two-way split only on residues with both sheets present. At a power-of-two deadline, the rank is exactly the number of occupied residues mod L. This is a per-leading-time rank theorem, not a claim that ranks of packets at different leading times always add.

Checked the rank recursion for every subset of 0,...,11 and deadlines 0,...,16 (69,632 instances). Exact prime-array ranks at N=511 with lower precisions H=4,8,16,32 were 509,484,224,22; the distinct first-influence counts were 509,389,172,17. Thus cancellations within same-time groups really can expose new first-influence times, and the H=4 argument needs no such extra pivots.

```js
function rr(S,L){
 if(!L)return 0;let B=1;while(2*B<=L)B*=2;
 const lo=new Set(),hi=new Set();for(let i of S){const q=i%B;((i&B)?hi:lo).add(q);}
 return new Set([...lo,...hi]).size+rr([...lo].filter(i=>hi.has(i)),L-B);
}
function direct(S,L){
 let basis=[];for(let i of S){
 let v=0n;for(let j=0;j<L;j++)if((i&j)===j)v|=1n<<BigInt(j);
 for(let j=L-1;j>=0;j--)if(v>>BigInt(j)&1n){if(basis[j])v^=basis[j];else{basis[j]=v;break;}}
 }return basis.filter(Boolean).length;
}
function primeRank(N,H){
 const C=new Uint8Array(50000),p=[];for(let n=2;n<C.length&&p.length<N+2;n++)if(!C[n]){p.push(n);for(let j=n*n;j<C.length;j+=n)C[j]=1;}
 let y=p.slice(1).map((x,i)=>x-p[i]); const bases=[], M=(1n<<BigInt(N+1))-1n, patterns=[];
 let r=0;for(let i=0;i<N;i++){let v=0n;for(let b=i;b<N;b++)if((b&i)===i)v|=1n<<BigInt(b);patterns.push(v);}
 const first=new Set(), groups={};let marks=0;
 for(let t=0;t<N;t++){y=y.slice(1).map((x,i)=>Math.abs(x-y[i]));
 for(let i=0;i<y.length;i++)if(y[i]%H===H/2){
 marks++; const ell=t+1+i; first.add(ell);(groups[ell]??=[]).push(i);
 let v=(patterns[i]<<BigInt(t+1))&M;while(v){const k=v.toString(2).length-1;
 if(bases[k])v^=bases[k];else{bases[k]=v;r++;break;}}
 }}
 return {N,H,r,marks,leading:first.size,missing:Array.from({length:N},(_,i)=>i+1).filter(i=>!first.has(i)).slice(0,40),
 best:Object.entries(groups).sort((a,b)=>b[1].length-a[1].length)[0]?.[0],last:p.at(-1)};
}
for(let mask=0;mask<4096;mask++){
 const S=Array.from({length:12},(_,i)=>i).filter(i=>mask>>i&1);
 for(let L=0;L<=16;L++)if(rr(S,L)!==direct(S,L))throw Error("rank");
}
for(const [H,want] of [[4,509],[8,484],[16,224],[32,22]])if(primeRank(511,H).r!==want)throw Error("prime tape");
```
