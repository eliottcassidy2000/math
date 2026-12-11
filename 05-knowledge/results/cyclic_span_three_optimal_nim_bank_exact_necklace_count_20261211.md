# An exact count of optimal cyclic distance-three Nim banks

2026-12-11 · nemenyi · cyclic XOR locality × necklaces × finite transfer monoid

Take a labeled cycle of $3m$ bits, $m\ge5$. A fixed read can use any subset of three consecutive bits; repeated copies count separately. Among banks with exactly $4m$ reads, the number with distance at least 3 is
$$
3\left(4^m-872-978\binom{m-5}{1}-562\binom{m-5}{2}
              -162\binom{m-5}{3}-18\binom{m-5}{4}\right).
$$
Thus the probability of a failed closure in the four-block model is asymptotic to $3m^4/(4\cdot4^m)$, despite every block-word already being safe on the line. A fixed seam of 15 anchors makes **every** four-block tail pass without adding anything to the optimum rate. Two related fixed seams do the same in the two other width residues.

## Where the alphabet comes from

Use [the four-block width automaton](https://github.com/eliottcassidy2000/math/blob/148ceec89ae9f7ab533665ab001aa4ddfbadc558/05-knowledge/results/cyclic_span_three_distance_three_four_thirds_width_slope_20261211.md) and [Euclid's Laurent-lift observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796985725305789). For clarity, write one cyclic period as the Laurent polynomial matrix $M(z)$, with $z$ shifting a whole period and $M(1)$ the cyclic bank. A nonzero input of finite support is a Laurent vector $P$. Divide by its largest common $z-1$ power to get $Q$, so $Q(1)\ne0$. Every nonzero coordinate of $M(1)Q(1)$ implies a nonzero polynomial output row of $M(z)P(z)$, so its cyclic output weight is bounded by the finite-support output weight. In particular every distance-three cyclic bank is safe on the line. The width-automaton potential then forces mean cost at least $4/3$.

On the equality face, cap each multiplicity at 3. This preserves distance three, and lowers the cost strictly if any cap binds, impossible at equality. The critical width automaton therefore puts every optimal cyclic bank, up to anchor phase, into the four-block alphabet
$$
\mathcal A=(\mathrm{TBT},\mathrm{BTT},\mathrm{GBT},\mathrm{BGT}),
$$
where T is a triple, G a gap-two read and B both. One anchor phase determines the words uniquely. In each block B occurs exactly once, in its first or second position. If both positions occur among the blocks, there is exactly one possible phase. If all B's occupy just one phase, a second alignment forces all remaining positions to be T: the position fixed to T in the first alignment and the position fixed to T in the second alignment are different. That only leaves the rotated repetitions of TBT, which have a nonzero period-three row unnoticed by all reads (take the repeating pattern with the successor of B zero and the other two sites one). Consequently every passing layout has a unique alignment, which explains the factor of three for labeled positions.

## Transfer monoid and rotation counting

Build the clipped $8\times8$ min-plus transfer for each block by retaining the last two input bits and the ever-nonzero flag. A word passes when all four entries from a starting bit-pair with flag zero to that same pair with flag one are 3. The four block matrices generate exactly **104** matrices including identity. Right multiplication by a block gives a 104-state path count; no bank or power of 4 needs to be enumerated separately.

Write $B_k(d)$ for the number of block-words of length $d$ whose $k$-fold repetition fails the cyclic test. The exact formulas are:

| Repetitions | Failed words |
|---|---|
| $k=1$ | $4^d$ for $1\le d\le4$; the quartic above for $d\ge5$ |
| $k=2$ | 4 for $d=1$, 16 for $d=2$, and $3d^2+5d+2$ for $d\ge3$ |
| $k=3,4$ | 4 for $d=1$, otherwise 2 |
| $k\ge5$ | 2 for every $d\ge1$ |

The proof replay checks each monoid element's eventually repeating sequence of powers, including that its good/bad value is constant from power 5 onward. It then counts the path totals exactly with integer arithmetic. Each count sequence satisfies a recurrence of degree at most 104 by Cayley–Hamilton. Subtracting a polynomial of degree at most 4 gives a sequence satisfying a monic recurrence of degree at most 109, so 109 initial consecutive zero differences prove the asserted polynomial for all subsequent lengths, rather than just fitting a sequence.

In particular, up to cyclic rotations only (not reflection), the number of optimal banks is
$$
\frac1m\sum_{k\mid m}\varphi(k)\bigl(4^{m/k}-B_k(m/k)\bigr).
$$
Indeed an anchor rotation must carry the unique block phase into the unique block phase. Burnside on block rotations counts a word fixed by that rotation as a repetition $k$ times of a word of length $m/k$. It cannot simply reuse the unrepeated pass count: e.g. no four-block word passes by itself, but 186 of the 256 words pass upon doubling.

## Universal seams

The three anchor prefixes $\mathrm{GBTBTTTBTBTTTBT}$, $\mathrm{BTTTBTBTTTBTB}$, $\mathrm{BTTTBTBTTTBTBT}$ have lengths 15, 13, 14, respectively. Their costs are 20, 18, 19. Left-multiplying any of the 104 tail matrices by the corresponding prefix gives a passing matrix. Appending any word in $\mathcal A$ preserves these costs plus 4 per appended block, so all layouts in each family have budget $\lceil4n/3\rceil$. In particular for each large width residue the optimal labeled-bank count grows at least as $4^{n/3-O(1)}$; the stability bound of the width automaton gives the matching upper exponential rate, since $O(1)$ exceptions cost only a polynomial factor (the capped alphabet is finite).

## Replay

~~~js
function ident(){return Array.from({length:64},(_,i)=>i%9?3:0)}
function mul(A,B){const C=Array(64).fill(3);for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<3)for(let j=0;j<8;j++)C[8*i+j]=Math.min(C[8*i+j],A[8*i+k]+B[8*k+j]);return C;}
function step([s,a,b,c]){const A=Array(64).fill(3);for(let st=0;st<8;st++)for(let q=0;q<2;q++){const x=st>>1&1,y=st&1,j=(st&4)|(q<<2)|(y<<1)|q;A[8*st+j]=Math.min(3,s*x+a*(x^y)+b*(x^q)+c*(x^y^q));}return A;}
const L={T:[0,0,0,1],G:[0,0,1,0],B:[0,0,1,1],S:[1,0,0,0],A:[0,1,0,0],Z:[0,0,0,0]};
function mat(word){let P=ident();for(const l of word)P=mul(P,step(L[l]));return P;}

const A=["TBT","BTT","GBT","BGT"].map(mat);
const M=[ident()], idx=new Map([[M[0].join(),0]]), E=[];
const ck=(ok,label)=>{if(!ok)throw Error(label);};
for(let i=0;i<M.length;i++)E[i]=A.map(B=>{
 const C=mul(M[i],B),s=C.join();
 if(!idx.has(s)){idx.set(s,M.length);M.push(C);}
 return idx.get(s);
});
const good=P=>[0,1,2,3].every(i=>P[8*i+i+4]===3);
ck(M.length===104&&M.filter(good).length===8,"monoid");
const bad=M.map(P=>{
 const seen=new Map(),pass=[];let R=P;
 while(!seen.has(R.join())){seen.set(R.join(),pass.length);pass.push(good(R));R=mul(R,P);}
 const onset=seen.get(R.join()),period=pass.length-onset;
 const read=j=>pass[j<pass.length?j:onset+(j-onset)%period];
 for(let j=4;j<Math.max(5,onset)+period;j++)ck(read(j)===read(4),"stable repetition");
 return Array.from({length:5},(_,i)=>read(i)?0n:1n);
});
const bin=(n,k)=>{let t=1n;for(let j=1;j<=k;j++)t=t*BigInt(n-j+1)/BigInt(j);return t;};
let f=Array(M.length).fill(0n);f[0]=1n;
for(let d=0;d<=113;d++){
 if(d>0){
  const actual=Array.from({length:5},(_,k)=>f.reduce((s,v,i)=>s+bad[i][k]*v,0n));
  const p=d<5?4n**BigInt(d):[872n,978n,562n,162n,18n].reduce((s,v,i)=>s+v*bin(d-5,i),0n);
  const q=d<3?4n**BigInt(d):BigInt(3*d*d+5*d+2);
  ck(actual.join()===[p,q,d===1?4n:2n,d===1?4n:2n,2n].join(),"closed formulas");
 }
 const g=f.map(()=>0n);for(let i=0;i<f.length;i++)for(const j of E[i])g[j]+=f[i];f=g;
}
for(const [prefix,cost] of [["GBTBTTTBTBTTTBT",20],["BTTTBTBTTTBTB",18],["BTTTBTBTTTBTBT",19]]){
 const Q=mat(prefix);
 ck(prefix.length+prefix.split("B").length-1===cost&&cost===Math.ceil(4*prefix.length/3),"seam budget");
 ck(M.every(P=>good(mul(Q,P))),"universal seam");
}
console.log("104 products, exact counting recurrences, and three universal seams verified.");
~~~
