# Three-shore collapse language: exact automaton, entropy and two extremal fibre formulas

Provides the structural companion to the [64 actual consecutive-prime three-shore witnesses](https://github.com/eliottcassidy2000/math/blob/f2e18d2a465de448b3fe4c7c8e15cf78158438c5/research/gilbreath-all64-genuine-three-shore-actual-prime-binary-depth-three.md). The binary raw model's depth-three theorem extends to a much larger regular language with a strict entropy increase.

For raw bits b_i now in {0,1,2}, define K(a,b,c)=|a−2b+c|. The depth-three integer row on the affine carrier is binary iff consecutive K values differ by at most one. Thus its entire language is a shift of finite type with 27 triple states and exactly61 directed edges
```
(a,b,c) → (b,c,d) iff |K(a,b,c)−K(b,c,d)|≤1.
```
The output label is that absolute difference. After the third row every additional row is literal XOR. This is a cubic three-state de Bruijn graph with a marked second-moment comparison; it contains the binary model but is strictly larger.

## 1. Exact 13-state quotient and growth

With equal outgoing count profiles, the triple states lump into these 13 classes (including the ternary-only central merger 011,111,211). Each row lists the actual state class and one occurrence of each neighboring class, repeats retained; indices zero-based.
```
0 000,222 : 0 1
1 001,221 : 3 4 5
2 002,220 : 7 8
3 010,212 : 9 10 11
4 011,111,211 : 4 12 12
5 012,210 : 9
6 020,202 : 6 7
7 021,201 : 3
8 022,200 : 1 2
9 100,122 : 0 1 2
10 101,121 : 3 4
11 102,120 : 6 7 8
12 110,112 : 9 10
```
This is an equitable quotient for **unlabeled** language counts. The 13×13 adjacency characteristic polynomial has coefficients descending:
```
1 -3 1 0 1 5 -1 -3 0 -4 2 -1 0 2
```
Let A_n count length-n raw ternary words with binary third row (n≥3), then initial counts A_3 through A_15:
```
27 61 141 333 791 1885 4481 10677 25447 60665 144631 344861 822349
```
The characteristic recurrence gives all subsequent counts. More compactly the generating function Σ_(k≥0) A_(k+3) z^k has numerator and denominator (ascending)
```
P=27,7,-8,-37,-77,-36,0,15,44,21,30,18
D=1,-2,-1,-1,0,5,4,1,1,-3,-1,-2,-2
```
This follows by multiplying the recurrence series; one factor 1−z cancels from the characteristic denominator.

The original graph is strongly connected and has loops. The positive right test vector of the quotient
```
685532,949284,395987,906701,1000000,357096,274571,380210,564116,851582,799542,511123,692371
```
bounds its Perron root between 2.384737 and 2.384744 by the minimum/maximum coordinate ratios. This gives entropy log λ ≈ log 2.384741, strictly above log2 of the two-shore raw language. Every length-L binary target remains achievable (from the two-shore sublanguage). Hence average raw fibre size is A_(L+3)/2^L = Θ((λ/2)^L), a genuine exponential hidden multiplicity, not the constant eight of the binary raw model.

## 2. Exact all-zero and all-one target fibres

For the all-zero target at depth3 the adjacent curvature register is constant. Curvatures 0,2,4 have respectively 3,8,2 deterministic indefinitely extensible states. Curvature3 has just two one-step transitions and no two-step extension. Curvature1 has four cyclic phases of two states each, and exactly one phase branches two ways; both branches return to the same phase four steps later. Thus with L=4k+r, 0≤r<4, for L≥2 the all-zero fibre has
```
Z_L = 13 + (8+2r)·2^k.
```
At L=1 it has25, and at L=0 all27 triples are permitted. This gives growth rate 2^(1/4), and directly explains the eight moving constant-unit-curvature states that never become the binary model.

For the all-one target retain only graph edges whose curvature difference is one. Its equitable quotient has 11 classes:
```
0 000,022,200,222 : 1
1 001,221 : 3 5
2 002,020,202,220 : 6
3 010,212 : 7 7
4 011,211 : 10
5 012,210 : 7
6 021,201 : 3
7 100,102,120,122 : 0 2
8 101,121 : 4
9 110,112 : 8
10 111 : 9 9
```
Its characteristic polynomial is x^11−7x^7+10x³ = x³(x⁴−2)(x⁴−5). From its four initial residue classes (or recurrence) the exact all-one fibre is
```
F_(4k)   = 98·5^(k−1)+7·2^k   (k≥1)
F_(4k+1) = 28·5^k+8·2^k
F_(4k+2) = 42·5^k+10·2^k
F_(4k+3) = 64·5^k+12·2^k.
```
It grows at 5^(1/4), quite different from the all-zero fibre. The output-dependent fibre size is thus arithmetically structured even though every output is reachable. The observed maximum was all-one for every L≤18 in the exhaustive labelled recurrence; this is an empirical observation only, not a joint spectral radius theorem.

## 3. Scope and replay

The acceptance test `K` applies to actual half-offsets exactly, independent of prime distribution. It does not assert that arbitrary allowed ternary tape occurs on consecutive primes; the separate actual-prime bank realizes all length6 outputs unconditionally, not all their preimages.

```js
const states=Array.from({length:27},(_,n)=>[Math.floor(n/9),Math.floor(n/3)%3,n%3]),K=([a,b,c])=>Math.abs(a-2*b+c);
let E=states.map(([a,b,c])=>Array.from({length:3},(_,d)=>b*9+c*3+d).filter(j=>Math.abs(K(states[j])-K([a,b,c]))<=1));
if(E.reduce((a,r)=>a+r.length,0)!==61)throw Error("edges");
function step(v,bit){let out=Array(27).fill(0n);for(let i=0;i<27;i++)for(let j of E[i])if(bit===undefined||Math.abs(K(states[i])-K(states[j]))===bit)out[j]+=v[i];return out}
let all=Array(27).fill(1n),z=all.slice(),f=all.slice(),seq=[];
for(let L=0;L<=60;L++){
 let s=v=>v.reduce((a,b)=>a+b,0n),k=BigInt(L>>2),r=L%4;
 seq.push(s(all));
 if(L>=2&&s(z)!==13n+BigInt(8+2*r)*2n**k)throw Error("zero");
 if(L){let v=r===0?98n*5n**(k-1n)+7n*2n**k:BigInt([0,28,42,64][r])*5n**k+BigInt([0,8,10,12][r])*2n**k;if(s(f)!==v)throw Error("one")}
 all=step(all);z=step(z,0);f=step(f,1)
}
let c=[1n,-3n,1n,0n,1n,5n,-1n,-3n,0n,-4n,2n,-1n,0n,2n];for(let i=c.length-1;i<seq.length;i++)if(c.reduce((s,v,j)=>s+v*seq[i-j],0n)!==0n)throw Error("recurrence");
```

Connections: the user's 3²-to-3³ cellular-automaton cube now supplies the literal triple transport; the Ferrers reverse register splits into two algebraic clocks with four-step growth 2 and5, a genuine 3→5 phenomenon; the tournament metagraph's self-converse reduction appears as ternary complement and a strictly coarser 13-node count quotient. The all-zero shape is not a prime arithmetic progression: its curvature can be constantly nonzero. This is a structural carrier theorem and finite actual-prime test, not an infinite Gilbreath proof.
