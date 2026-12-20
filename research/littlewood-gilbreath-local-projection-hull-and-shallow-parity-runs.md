# Which local parity checks can see a Gilbreath run?

The [Gold32 tournament discussion of majority and pairwise compatibility](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md) distinguishes a true orientation constraint from its small projections. The same distinction for the normalized gap model in [Chase et al.](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf) has an exact answer at **every** depth. In contrast to the earlier [two-name inverse atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md), this asks what *all* small panels can certify, even noiselessly.

## Exact local projection hull

Let `D=1+shift` over F₂, so the parity of normalized absolute differences at depth d is D^d applied to the original half-gap word. On n bits, write R(d,b) for all words with D^d x identically b on its n−d output cells, taking this condition as vacuous for d≥n. A word passes the k-coordinate projection test if its assignment on each k-subset occurs in some word of R(d,b), possibly a different word for each subset.

For 1≤k≤n and d≥1, let j be the first integer ≥d with 2^popcount(j)≤k, or stop at n if there is no such j<n. The entire k-coordinate hull is:
* R(d,b) if j=d<n;
* R(j,0) if d<j<n;
* the full cube if j≥n.

Thus the exact locality needed to recover a nonvacuous run condition is **2^popcount(d)**, regardless of the width. In particular, coordinatewise majority (the pairwise hull) only remembers period P, where P is the next power of two at or above d. If d is itself a power of two, its original P-spaced equality or inequality is preserved. Otherwise the hull means x_i=x_(i+P), with no condition if those pairs do not yet fit. For example, depths 3 and 7 lose their run constraint to depths 4 and 8 respectively until panels have sizes 4 and 8; at depth 7, *all six- and seven-coordinate projections* are still insufficient.

### Proof

As vectors, the equation rows for R(d,b) correspond to the shifted polynomials (1+X)^d X^i with degree <n. They are independent and span precisely the degree-<n multiples of (1+X)^d. On an affine binary space a projected assignment is allowed exactly when it satisfies every dual equation supported within the projection: this is the annihilator description of the image of a linear map, translated by any solution. Hence the k-hull uses precisely the span of dual polynomials of Hamming weight at most k.

A nonzero polynomial with *exact* multiplicity m at X=1 has Hamming weight at least 2^popcount(m), attained by (1+X)^m. Here is an induction on m, with m=0 immediate. Write f(X)=A(X²)+XB(X²). In the variable t=X+1,
```
 f(1+t) = (A+B)(1+t²) + t B(1+t²).
```
The two parts have disjoint parity of powers of t. If m=2e>0, A+B has multiplicity e, and wt(f)=wt(A)+wt(B)≥wt(A+B)≥2^popcount(e). If m=2e+1, B has multiplicity e and A+B has strictly larger multiplicity (including infinity for zero). Therefore A also has multiplicity e, giving wt(f)≥2·2^popcount(e). The attaining polynomial follows by multiplying the factors 1+X^(2^i) for the set bits of m.

Consequently every weight-≤k dual row is divisible by (1+X)^j, and conversely the shifts of (1+X)^j themselves have weight ≤k and span all such multiples in the degree range. When j>d each of those shifts is the sum of an even number of original rows, since its multiplier contains 1+X. Its required right-hand side is therefore zero. For majority, two-coordinate consistency is preserved by every majority. Conversely to extend from a set of t−1 coordinates to t≥3, take three words that match the desired word except possibly at three different coordinates, and majority them. Induction gives the whole pair hull. The formula was also independently brute-checked in all widths through eight (45,040 tested word/parameter combinations).

This failure is visible on *actual consecutive primes*: the windows `67,71,73,79,83`, `47,53,59,61,67`, and `5,7,11,13,17` have cap-three half-gap parities `0110`, `1111`, `1010`, all with depth-three output zero. Their coordinate majority is `1110`, whose output is odd. This does **not** assume the majority word is another consecutive-prime block.

## All-height capped shallow run ceilings

Lengths below count **output cells** at depth d, not raw gaps. Column entries are even/odd. The first four columns are sharp admissible-shape ceilings, attained for arbitrarily large starts conditional on Dickson. They are unconditional upper bounds for actual starts above 37. For small actual starts the only larger entry is **cap 3, depth 1, odd: 6** at 5 to 29, rather than the admissible ceiling 4. Every other displayed ceiling is unconditional at all heights. The last four columns are exact actual-prime maxima with start ≤100,000,000.

| Half-gap cap | d=1 shape | d=2 shape | d=3 shape | d=4 shape | d=1 actual | d=2 actual | d=3 actual | d=4 actual |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 6/4 | 5/2 | 4/7 | 6/2 | 6/6 | 5/2 | 4/5 | 4/2 |
| 4 | 6/11 | 10/6 | 9/10 | 9/9 | 6/8 | 7/6 | 6/5 | 5/7 |
| 5 | 27/19 | 26/8 | 25/30 | 29/17 | 13/8 | 12/7 | 11/7 | 10/7 |


In particular, cap five admits **30 odd depth-three cells** in the sharp wheel bound although the exact actual maximum through 100 million is seven. The 33-gap witness `354353433323154515451323334335433` has span 222, and there are 84 distinct admissible words at this length. Constant odd output at depth three becomes constant even output at depth four by one XOR. At cap five its extremal shape accounts for the even depth-four maximum, but a general even depth-four run could also arise from constant *even* depth-three output. The previous [raw odd-gap ceiling](https://github.com/eliottcassidy2000/math/blob/74cdb80ae06e6e5808dc30c23c27c54aeabf28ee/research/littlewood-gilbreath-cap-five-odd-half-gap-run-sharp-wheel-28.md) is only one case of this new calculation.

### Replay and why finite verification bounds all heights here

The wheel state uses the last d raw parity bits and the current half-residue mod 1155. After every legal gap it checks the Pascal stencil, starting with gap d+1. An empty layer rules out all longer runs on that wheel: every longer run contains the missing initial length. At the remaining possible maxima enumerate the wheel paths using suffix reachability, retaining only words whose cumulative offsets miss one residue mod every prime through the number of marks. Higher primes cannot be covered by that many marks. Filtering partial paths when they already fill a residue set cannot lose a survivor. Starts ≤37 are checked separately by exact segmented prime enumeration. The scan extends 2048 beyond the start limit (more than the span of even the first forbidden word at these caps); lengths and tie counts are assigned by start, not endpoint.

For the conditional matching lower bounds, impose a separate prime larger than the span to force compositeness of each skipped even offset; take their CRT system and apply Dickson to the preserved admissible marked forms. This is a conditional *whole-pattern* argument, not the unconditional subselection conclusion of [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003). There is no implication here for growing Cramér-scale caps, higher unbounded depths, or the leading integer wall.

```js
function rail(H,d,b,W,limit=250){
const P=[3,5,7,11,13,17,19,23].filter(q=>W%q===0),u=Uint8Array.from({length:W},(_,x)=>+P.every(q=>x%q)),M=1<<d,U=M-1;let s=0;for(let i=0;i<=d;i++)if((i&d)===i)s|=1<<i;
const odd=x=>{let o=0;for(;x;x&=x-1)o^=1;return o}; const good=Array.from({length:2*M},(_,x)=>odd(x&s)===b);
const out=Array.from({length:W},(_,x)=>Array.from({length:H},(_,i)=>i+1).flatMap(g=>u[(x+g)%W]?[[((x+g)%W)*M,g]]:[]));
let v=new Float64Array(W*M),w=new Float64Array(W*M), tally=[];
for(let x=0;x<W;x++)if(u[x])v[x*M]=1;
for(let k=1;k<=limit;k++){let tot=0;w.fill(0);for(let i=0;i<v.length;i++)if(v[i])for(const [z,g] of out[i>>d]){const m=((i&U)<<1)|(g&1);if(k<=d||good[m]){w[z+(m&U)]+=v[i];tot+=v[i]}}tally.push(tot);if(!tot)break;[w,v]=[v,w]}
return {H,d,b,W,L:tally.at(-1)?null:tally.length-1,s:tally.slice(-8),tally};
}

function run(H,d,b,U,W=1155){
const ps=[3,5,7,11,13,17,19,23,29,31,37], M=1<<d, mask=M-1, I=W*M;
let s0=0;for(let j=0;j<=d;j++)if((j&d)===j)s0|=1<<j;
const lut=Array.from({length:2*M},(_,m)=>{let p=0;for(let x=m&s0;x;x&=x-1)p^=1;return p===b});
const allowed=x=>[3,5,7,11].every(q=>x%q);
const T=Array.from({length:I},(_,i)=>{let r=i>>d,a=[];if(!allowed(r))return a;for(let g=1;g<=H;g++){const z=(r+g)%W;if(!allowed(z))continue;const u=((i&mask)<<1)|(g&1);a.push([z*M+(u&mask),g,lut[u]]);}return a;});
const S=Array.from({length:U+1},()=>new Uint8Array(I));S[0].fill(1);
for(let k=1;k<=U;k++)for(let i=0;i<I;i++)S[k][i]=+T[i].some(([j,g,ok])=>ok&&S[k-1][j]);
const X=Array(U+1);for(let L=U;L>=d;L--){
const Q=ps.filter(q=>q>=13&&q<=L+1), bad=Q.map(q=>(1n<<BigInt(q))-1n),pow=Q.map(q=>Array.from({length:q},(_,i)=>1n<<BigInt(i)));const word=new Set;let paths=0,zmin=Infinity,witness="";
const warm=Array.from({length:d},()=>new Uint8Array(I));for(let k=d-1;k>=0;k--){const nxt=k===d-1?S[L-d]:warm[k+1];for(let i=0;i<I;i++)warm[k][i]=+T[i].some(([j])=>nxt[j]);}
function dfs(i,k,z,w,a){if(k===L){paths++;word.add(w);if(z<zmin){zmin=z;witness=w;}return} const n=k+1, row=n<d?warm[n]:S[L-n];
for(const[j,g,ok]of T[i])if((k<d||ok)&&row[j]){const v=z+g,c=a.map((m,h)=>m|pow[h][v%Q[h]]);if(c.every((m,h)=>m!==bad[h]))dfs(j,n,v,w+g,c);}
}
for(let a=0;a<W;a++)if(warm[0][a*M])dfs(a*M,0,0,"",Q.map(()=>1n));
X[L]=[L,paths,word.size,zmin,witness];if(paths)return X.filter(Boolean);
}return X.filter(Boolean);
}

function scan(N){
 const H=[3,4,5,6], R=Array.from({length:7},()=>Array.from({length:5},()=>[0,1].map(()=>[0,0,0,0]))), S=Array.from({length:7},()=>Array(10).fill(0)), masks=[1,3,5,15,17], P=[];
 for(let p=3;p*p<=N+2048;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
 const B=1<<20,A=new Uint8Array(B),tail=new Int32Array(8);
 let last=0, word=0,t=0;
 for(let lo=3;lo<=N+2048;lo+=2*B){
 const n=Math.min(B,Math.floor((N+2048-lo)/2)+1);A.fill(0,0,n);
 for(const q of P){if(q*q>=lo+2*n)break;let j=Math.max(q*q,Math.ceil(lo/q)*q);if(j%2===0)j+=q;for(let i=(j-lo)/2;i<n;i+=q)A[i]=1;}
 for(let i=0;i<n;i++)if(!A[i]){const p=lo+2*i;tail[t&7]=p;if(last){
 const g=(p-last)/2;word=((word<<1)|(g&1))&31;
 for(let hi=0;hi<H.length;hi++){const h=H[hi], z=S[h]; if(g>h){z[0]=0;for(let d=0;d<=4;d++)z[d+1]=0;continue;}
 const len=++z[0];
 for(let d=1;d<=4;d++)if(len>d){
 let v=word&masks[d];v^=v>>4;v^=v>>2;v^=v>>1;const b=v&1;
 const block=R[h][d][b], c=z[d+1];
 const run=c&&((c&1)===b)?(c>>1)+1:1;
 z[d+1]=(run<<1)|b;
 if(run===1)S[h][d+5]=tail[(t-d-1)&7];
 if(run>block[0]){const start=S[h][d+5];
 if(start>0&&start<=N){block[0]=run;block[1]=1;block[2]=start;block[3]=p;}
 }else if(run===block[0]){const start=S[h][d+5];if(start>0&&start<=N)block[1]++;}
 }
 } } last=p;t++;
 }
 }
 return H.map(h=>[h,R[h].slice(1).map(a=>a.map(b=>b.slice(0,4)))]);
}

const expected=[[3,1,0,7,7,6,1,19,"3331333"],[3,1,1,5,5,27,4,8,"21212"],[3,2,0,7,7,6,1,19,"3331333"],[3,2,1,4,4,24,2,8,"2132"],[3,3,0,7,7,6,1,19,"3331333"],[3,3,1,10,10,12,4,24,"3332313231"],[3,4,0,10,10,12,4,24,"3332313231"],[3,4,1,6,6,36,4,14,"233132"],[4,1,0,7,7,6,1,19,"3331333"],[4,1,1,12,12,6,4,30,"234321234321"],[4,2,0,12,12,6,4,30,"234321234321"],[4,2,1,8,8,16,6,20,"23124332"],[4,3,0,12,12,6,4,30,"234321234321"],[4,3,1,13,13,10,4,34,"3343332313231"],[4,4,0,13,13,10,4,34,"3343332313231"],[4,4,1,13,13,4,2,34,"4234332342121"],[5,1,0,29,28,384,352,84,"3515135331333515315133531333"],[5,1,1,21,20,2,2,60,"23432345454321234321"],[5,2,0,29,28,384,352,84,"3515135331333515315133531333"],[5,2,1,10,10,10,8,32,"3542312435"],[5,3,0,29,28,384,352,84,"3515135331333515315133531333"],[5,3,1,33,33,112,84,111,"354353433323154515451323334335433"],[5,4,0,33,33,112,84,111,"354353433323154515451323334335433"],[5,4,1,21,21,16,16,65,"234354324543323421215"]];
for(const [H,d,b,upper,L,count,words,short,witness] of expected){
 const hi=rail(H,d,b,1155,105).L;
 if(hi!==upper)throw Error("wheel bound");
 const z=run(H,d,b,hi)[0];
 if(JSON.stringify(z)!==JSON.stringify([L,count,words,short,witness]))throw Error("shape ledger");
}
const small=scan(37), actual=scan(100000000);
if(JSON.stringify(small)!=="[[3,[[[2,1,23,37],[6,1,5,29]],[[5,1,5,29],[1,3,3,11]],[[4,1,5,29],[4,1,17,43]],[[3,2,5,29],[1,4,3,17]]]],[4,[[[2,1,23,37],[6,1,5,29]],[[5,1,5,29],[1,3,3,11]],[[4,1,5,29],[4,1,17,43]],[[3,2,5,29],[1,4,3,17]]]],[5,[[[2,1,23,37],[6,1,5,29]],[[5,1,5,29],[1,3,3,11]],[[4,1,5,29],[4,1,17,43]],[[3,2,5,29],[1,4,3,17]]]],[6,[[[2,1,23,37],[6,1,5,29]],[[5,1,5,29],[1,3,3,11]],[[4,1,5,29],[4,1,17,43]],[[3,2,5,29],[1,4,3,17]]]]]")throw Error("small-start ledger");
if(JSON.stringify(actual)!=="[[3,[[[6,8,344231,344269],[6,1,5,29]],[[5,9,5,29],[2,1220,67,83]],[[4,9,5,29],[5,5,246907,246947]],[[4,5,246907,246947],[2,103,43,71]]]],[4,[[[6,8,344231,344269],[8,1,55793,55843]],[[7,1,55793,55843],[6,2,923939,923987]],[[6,1,55793,55843],[5,11,246907,246947]],[[5,1,55793,55843],[7,1,61,109]]]],[5,[[[13,1,4201,4289],[8,3,55793,55843]],[[12,1,4201,4289],[7,1,1726903,1726957]],[[11,1,4201,4289],[7,3,59351,59419]],[[10,1,4201,4289],[7,3,61,109]]]],[6,[[[13,1,4201,4289],[10,3,2967359,2967427]],[[12,1,4201,4289],[10,2,370387,370483]],[[11,1,4201,4289],[9,1,1652863,1652929]],[[10,1,4201,4289],[9,1,3951109,3951197]]]]]")throw Error("actual ledger");
console.log(actual);
```
