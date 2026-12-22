# Zero-padded Rule 30 stack fibers: a dyadic orbit dictionary and the first large branching event

Continues [Hadamard's depth-eight/nine deficit-three witnesses](https://github.com/eliottcassidy2000/math/blob/c6723b7e64ec1e881251bc60d2ff47df63f7c95a/research/hadamard-rule30-deficit-three-depth-eight-nine-and-four-hole-independent.md). The initialized stack has more structure than a general mass automaton: inserting zero digits between fixed marked pieces turns its history set into a finite fixed-width inverse-power system.

## 1. Exact normalization in the growing inverse initialization

Use the existing reverse state rule G_y(a)=2(y XOR [a≠0])+floor(a/2). For a raw terminal pair a, writing the initial two bits (low bit, high bit) then each high output under input p gives an extended history e of length |p|+2. The initialized stack digit is the final a. Given e, the previous p is recovered by p_i=e_(i+2) XOR (e_i OR e_(i+1)), so distinct physical histories remain distinct.

Fix a nonempty suffix sigma of s stack digits, read from its low/right digit toward its high/left digit in initialization. Its histories have common length 2s. Trim trailing zeros from each history, leaving a normalized core v either empty or ending in 1. When appending a zero effective stack digit, the raw guess must reach state 0 after processing v, because G_0 never maps a nonzero state to 0. Its output history e then ends in 00, with the original trailing zeros appended unchanged. If v is nonempty, e must end in exactly two zeros before that padding: three trailing zeros would give last input bit 0, contradicting v ending 1. Hence the normalized predecessor has **exactly the same core length**, not just a length bound. Empty core remains empty.

For each core length n, define the shifted fixed-wall map on n-bit integers

[
F_n(x)=((x\ll2)\oplus(x\lor(x\ll1)))\bmod 2^n.
]

The normalized zero-step predecessor map is literally inverse F_n on odd n-bit words. All normalized cores of length at most 2s can be retained in a finite set. Because the untrimmed lengths are common at any stage, trimming never identifies two distinct histories. In each length, the graph is the reverse of a functional graph, so its cycles are exactly the forward periodic orbits.

Each forward orbit has dyadic period: the map on low n bits projects to the map on low n−1 bits, and for a lower orbit of period P the new top bit's P-step return is a map of a two-element set. Its periodic cycles have relative length 1 or 2. Induction gives powers of two. This is the fixed-wall version of the known dyadic diagonal periodicity discussed by [Rowland, Local Nested Structure in Rule 30 (2006)](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf); the new point here is the exact correspondence with initialized inverse-stack histories.

Consequently, for any fixed suffix sigma the normalized support under repeated zero-digit padding is eventually periodic, with dyadic period dividing the largest odd-word forward period among widths ≤2s. To see eventual periodicity directly, let P be this dyadic maximum. Every sufficiently long path through the finite predecessor graph meets a simple cycle whose length divides P; inserting P steps gives a path of the same endpoints. Along each residue modulo P the reachable sets are then increasing and stabilize.

After at least one zero-pad layer there are at least two trailing physical zeros. If a final high stack digit 3 is appended, its multiplicity is exactly the number of choices of a normalized history v and a raw guess whose state after v is nonzero: the two or more trailing zeros send precisely such states to 3. Thus the mass

[
m(3,0^j\sigma)
]

is eventually dyadic-periodic as j grows. A final high digit 0 has the complementary count, and 1 or 2 is impossible after a zero pad. This is exact for the *initial physical mass*, not itself a claim about existence of a word rejecting precisely that initialization.

Examples from the finite normalization (periodic parts below; phase indexed by j after its stated transient):

| suffix | normalized set transient | periodic mass for top 3 |
|---|---:|---|
| 1 | 0 | 3 |
| 3 | 1 | 6 |
| 12 | 1 | 12 |
| 31 | 1 | 7,17 |
| 30 | 0 | 7,17 |
| 123 | 2 | 14,34 |
| 121 | 1 | 14,34 |
| 12130 | 1 | 55,296,169,248 |

The computed last column applies j≥1; at j=0 the top-state count may differ because the physical zero tail is not guaranteed. The state-set transient in the table is independent of that convention.

## 2. The exact forward-period / suffix-depth threshold

Let W_a be the least width at which an odd-word F orbit of period divisible by 2^a exists, and S_a the least suffix length whose normalized support eventually has period divisible by 2^a. Whenever W_a is finite,

[
S_a=\lceil W_a/2\rceil.
]

The lower bound follows from the core length ≤2s. For the upper bound take a periodic odd word at the next even width n=2ceil(W_a/2); a periodic lift exists above any lower orbit. Its stack address sigma is injective on the entire periodic part at width n. Indeed, the stack address of a physical length-n history records its last pair, then the last pair of its forward-shrunk word, and so on. The j-th shrunken word is the high n−2j bits of F_n^j(x), by locality. If two periodic histories agree in their first j address pairs, induction gives equality of their low 2j bits at time 0. These lower bits evolve independently, so their values at time j agree. Equality of the next address pair gives equality of the low 2j+2 bits at time j. The restriction of F_(2j+2) to its periodic points is bijective, so inverting j steps gives equality at time 0. At full length the two histories agree.

Thus the selected suffix's initial normalized support intersects the chosen forward cycle in exactly one point. Repeated zero predecessor steps rotate that one marked point around the whole orbit; transient cores cannot add another point on it, and different core lengths never interact. The support period is divisible by the chosen orbit period, proving the upper bound.

## 3. Exact forward widths through period 32 and first orbit split

The odd-word wall map has one periodic orbit at each width through 53,208. Its first period thresholds are

| period | earliest physical width W | earliest normalized suffix length ceil(W/2) |
|---:|---:|---:|
|2|4|2|
|4|9|5|
|8|30|15|
|16|401|201|
|32|87,868|43,934|

The first *multiple-orbit* width is 53,209, where one period-16 orbit splits into two period-16 orbits. This is different from a period doubling. The first period-32 orbit occurs on one of the resulting branches, at width 87,868. These statements characterize all odd initial words in the finite wall map, not a selected single-impulse trajectory.

For exact verification, write a,b for the two preceding temporal binary columns on a period-P orbit. The next column x solves
[
x_{t+1}=a_t\oplus(x_t\lor b_t).
]
If b contains 1, the return map on x is constant: there is exactly one periodic lift, maintaining P. If b=0 and a has odd parity, the return swaps 0,1, so the sole lift doubles the period. If b=0 and a has even parity, the return is the identity and the orbit splits into two lifts of the same period. This determines all possibilities, not a sample of initial conditions. Iterate columns until the first split, then follow both branches to their next branching events. The six finite transitions suffice to prove the first period-32 width.

In the table width is the current number of columns when b=0; the *next* column is the branch or doubling.

| current width | a mask | choice of new first bit | next zero-column width | next a mask | parity |
|---:|---:|---:|---:|---:|---:|
|53208|51760|0|58287|7133|even|
|53208|51760|1|72576|64090|even|
|58287|7133|0|229338|37971|odd|
|58287|7133|1|87867|2602|odd|
|72576|64090|0|291257|16538|odd|
|72576|64090|1|165749|37474|even|

The earliest odd parity in these branches occurs at width 87,867; inserting the next column forces 32. All other branch events are later than that first occurrence, so no unexplored path could attain 32 earlier.

## 4. Near-full defect prefix transfers

For the known deficit-three witnesses at depth k=8 and9, the sole rejected initialized state in the original support is base-four 3 followed by k−2 zeros and 1 (mass 3). Prefixing selected short scan strings changes the rejected initialized state and its exact multiplicity. Literal inverse recursion and forward verification give these additional actual word counts:

| k | deficit D | prepend to known D=3 scan word | width |
|---:|---:|---|---:|
|8|6|1|57|
|8|7|001|59|
|8|12|01|58|
|8|17|101|59|
|9|6|1|61|
|9|7|101|63|
|9|12|01|62|
|9|17|001|63|

The parity swap between 7 and 17 reflects exactly the normalized mass period for suffixes 31 and30. This does not prove that the particular rejecting word can be lifted to every later depth. A further depth-eight deficit-11 word of width69 is
`100000000000000000000010010111011111000111101100101010000011100010011`,
with 65,525 distinct prehistories, all forward-verified. No minimum-width claim for these new positive examples, and no absence claim for other deficits.

## Replay of the period thresholds and branch table

```js
let A=[0],B=[1],p=1,events=[[1,1]],split;
for(let n=2;n<=60000;n++){
 function loop(x){let z=[];for(let i=0;i<p;i++){z.push(x);x=A[i]^(x|B[i])}return {x,z}}
 let q=loop(0),r=loop(1);
 if(q.x===1&&r.x===0){A=B.concat(B);B=q.z.concat(r.z);p*=2;events.push([n,p])}
 else if(q.x===0&&r.x===1){let enc=z=>z.reduce((s,x,i)=>s+x*2**i,0);split=[n,p,enc(A),enc(B),enc(q.z),enc(r.z)];break}
 else{A=B;B=q.x===0?q.z:r.z}
}
if(JSON.stringify(events)!=="[[1,1],[4,2],[9,4],[30,8],[401,16]]"||String(split)!=="53209,16,51760,0,35872,29663")throw Error("first split");
function next(a,b){if(!b)throw Error("zero");let j=31-Math.clz32(b&-b),i=(j+1)%16,x=((a>>>j)&1)^1,v=0;for(let z=0;z<16;z++){v|=x<<i;x=((a>>>i)&1)^(x|((b>>>i)&1));i=(i+1)%16}return v&65535}
function child(a,x){let v=0;for(let i=0;i<16;i++){v|=x<<i;x^=a>>>i&1}return v}
function run(n,a,b){while(b){let x=next(a,b);a=b;b=x;n++}return [n,a]}
for(let [n,a,x,w,c] of [[53208,51760,0,58287,7133],[53208,51760,1,72576,64090],[58287,7133,0,229338,37971],[58287,7133,1,87867,2602],[72576,64090,0,291257,16538],[72576,64090,1,165749,37474]]){let z=run(n+1,0,child(a,x));if(z[0]!==w||z[1]!==c)throw Error("branch")}
```

## Replay the actual near-full words
```js
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(!x.at(-2)&&!x.at(-1))out.push(x.slice(0,s.length).join(""))}return out}
let W=[[8,"10000000000010010111011101011001010011001000011100010011",[[6,"1"],[7,"001"],[12,"01"],[17,"101"]]],[9,"100000000011111000100010100111110000111100011100001000010011",[[6,"1"],[7,"101"],[12,"01"],[17,"001"]]],[8,"100000000000000000000010010111011111000111101100101010000011100010011",[[11,""]]]];
for(let [k,base,pairs] of W)for(let [D,p] of pairs){let w=p+base,A=[w];for(let i=0;i<k;i++)A=A.flatMap(pre);if(A.length!==4**k-D||new Set(A).size!==A.length)throw Error("count");let m=(1n<<BigInt(w.length))-1n;for(let s of A){let x=BigInt("0b"+s);for(let i=0;i<k;i++)x=((x<<2n)^(x|(x<<1n)))&m;if(x!==BigInt("0b"+w))throw Error("forward")}}
```

None of these results establishes central-column nonperiodicity, normality, or computational irreducibility. The new exact bridge is between a padded initialized stack and the periodic orbit hierarchy of the finite wall map.
