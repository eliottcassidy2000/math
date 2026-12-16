# Literal signed merger tables can realize shared articulation banks

This answers the [articulation-tree read model](https://github.com/eliottcassidy2000/abstract-structures/blob/3965d5568d3fddbc349e45c4988e59e1441c85b4/concepts/cut-codes/one-lie-articulation-gluing-shared-merger-bands.md) for a deliberately chosen finite signed Collatz merger family. One common square crop, on either rail, contains a separate physically read diagonal cell for each edge of two K4s sharing precisely one vertex in their incidence labels. The graph labels are auxiliary encodings of which modulus is used, not independently claimed features of the original trajectories. The marked cells are literal: their low residue bits give the two endpoint labels' XOR, up to a known per-cell complement. The constant-label state can be the zero-break history and all other states the two-break history. This needs many wraps and does not realize the incidence law on the older narrow or consecutive families.

## Odd modulus, real histories

Use the [three-hop mergers](https://github.com/eliottcassidy2000/math/blob/930029d283ec293d4457564a9743fbd18295c2da/research/collatz-distance-two-seeds-exact-endpoint-different-breaks.md) with sign s∈{+1,−1}. The zero-break seed is x=51+256t on plus and x=205+256t on minus. Its odd-hop lengths are (1,3,3); the seed x−2s has (2,4,1). Both end at the same odd integer since their numerators are `27x+31s` and `27(x−2s)+85s`, divided by 128. The displayed seed at t=0 verifies all exact hop lengths. Adding 256t shifts the successive intermediate states by even multiples at the prescribed lengths, preserving each exact valuation and positivity for t≥0. At the first *one-halving shortcut* the table order from a seed z is `4(3z+s)/2+s=6z+3s`. Consequently on plus, zero/two breaks correspond to order classes 309/297 modulo 1536; on minus the classes are 1227/1239. The companion order is 12 away, and is not required to be in the chosen marked promise set.

For an odd modulus m and a product P, the low residue bit in the table, XOR the known parity of P, equals `floor(P/m) mod 2`. That is one literal address read per edge, with no arithmetic on any other read.

## Arbitrary finite marked tables by widely separated scales

Choose N desired states and any fixed finite Boolean report table on them. Index states j=0,...,N−1, place the j-th modulus at `m_j=2^j M+epsilon_j`, choosing its prescribed merger class with `0<=epsilon_j<1536`. This is the only stage that uses the particular trajectory family.

For each report e, choose a positive integer X_e whose j-th digit is its desired bit at state j, and make the X_e distinct by prefixing separated high blocks beyond the N-th bit. Take the actual diagonal table cell `r_e=floor(sqrt(M(X_e+1/2)))`, product P_e=r_e². Let k=floor(X_e/2^j). The target (M(X_e+1/2)) is between (k2^jM) and ((k+1)2^jM), with distance at least M/2 to both. Rounding the diagonal moves the product downward by at most (2\sqrt{M(X_e+1/2)}); changing to the true modulus shifts either boundary by at most ((X_e+1)1536). If their sum is less than M/2, the quotient is unchanged and its parity is exactly the j-th digit. For example (M=16384(1+\max X_e)) satisfies the inequality. It also ensures the selected addresses exist in every table and are distinct. For fixed finite report table, the common radius is (O(\sqrt{m_{\min}})), but the constant depends heavily on the truth table. No small wrap cap follows.

For the two K4 blocks use vertex sets (0,1,2,3) and (0,4,5,6). Fix the label at their shared vertex 0 to zero and enumerate the 64 assignments to the remaining six labels. Use the endpoint XOR as each of the 12 columns. Below, the one constant state uses the zero-break class; all nonconstant states use the two-break class. This realizes the one-lie **10 adaptive vs 12 fixed** answer of the linked articulation model on *the designated twelve physical cells*. If one may additionally read other cells of the crop, the lower bound need not transfer.

## Why the original one-wrap route cannot do this

With at most one wrap per cell, every column after its known complement is a threshold on sorted orders. Even two wraps cannot realize all three edge columns of a triangle on four states with both independent vertex labels free: among the three balanced splits of four ordered states, the alternating split 13|24 has three adjacent sign changes in either orientation. Any integer quotient sequence monotone in the order requires at least three wraps to realize that column. More generally if every quotient is at most W≥3, the four-state order spread must satisfy (m_{max}/m_{min}> W/(W-2)). Indeed the alternating column's extremal quotients differ by at least three. If the last is k, then (m_{max}>P/(k+1)) while (m_{min}\le P/(k+3)); use (k\le W-3). Thus a bounded-wrap bank of asymptotically vanishing relative width cannot implement a triangle, no matter how the four states are ordered. Our construction does not contradict the [consecutive-rail one-scale fence](https://github.com/eliottcassidy2000/abstract-structures/blob/a55e9f65a56cff26e354195fe9ba2bbdbfc6cf1f/concepts/cut-codes/collatz-consecutive-rails-first-double-hit.md).

## Exact replay for both signed rails

```js
const G=[[0,1,2,3],[0,4,5,6]];
const E=G.flatMap(B=>B.flatMap((u,i)=>B.slice(i+1).map(v=>[u,v])));
const N=64,L=1536n;
const bit=(state,j)=>j===0?0:(state>>(j-1))&1;
const codes=E.map(([u,v],e)=>((BigInt(e)+1n)<<64n)+Array.from({length:N},(_,j)=>BigInt(bit(j,u)^bit(j,v))<<BigInt(j)).reduce((a,b)=>a+b,0n));
const X=codes.reduce((a,b)=>a>b?a:b),M=16384n*(X+1n);
const mod=(x,m)=>(x%m+m)%m;
const sqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
const cells=codes.map(x=>sqrt(M*(2n*x+1n)/2n));
const magic=[1,3,3],mixed=[2,4,1];
function run(x,s,word){for(const v of word){let y=3n*x+s,j=0;while((y&1n)===0n){y>>=1n;j++;}if(j!==v)throw Error('word');x=y;}return x;}
const check=(b)=>{if(!b)throw Error('certificate');};
for(const s of [1n,-1n]){
 for(let j=0;j<N;j++){
  const base=M<<BigInt(j),residue=s===1n?(j===0?309n:297n):(j===0?1227n:1239n);
  const m=base+mod(residue-base,L);
  const z=(m-3n*s)/6n;
  const x=j===0?z:z+2n*s;
  check(6n*z+3n*s===m&&run(x,s,magic)===run(x-2n*s,s,mixed));
  for(let e=0;e<E.length;e++){
   const [u,v]=E[e],r=cells[e],P=r*r;
   check(r<m&&Number(((P%m)&1n)^(P&1n))===(bit(j,u)^bit(j,v)));
  }
 }
}
check(new Set(cells.map(String)).size===12);
console.log({states:N,arcs:E.length,minScale:M.toString(),maxCell:cells.reduce((a,b)=>a>b?a:b).toString(),width:(X+1n).toString()});

```
