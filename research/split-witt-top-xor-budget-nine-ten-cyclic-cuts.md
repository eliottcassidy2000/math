# The hidden top-XOR budget is exact at nine and ten names too

[The four-through-eight result](https://github.com/eliottcassidy2000/math/blob/cd7f0921c94540b0bfce959760199e1a3188eb64/research/split-witt-top-xor-budget-four-through-eight-names.md) reduces the last unreported anchored XOR to the ordinary width of a common binary code. The next two name counts still share one exact ordinary width law, but now there are two genuine exceptions to the cut bound.

For q=9 or 10, let L_q(d) be the least width of q binary words at pair distance ≥d; set L_q(0)=0 for the common-column problem. Then
```
L_q(1)=4,  L_q(2)=5,
L_q(d)=ceil((9d+4(d mod 2))/5)  for d≥3.
```
For odd d the within-parity pairs cost an extra unit. There are at least 16 such pairs at q=9 and 20 at q=10; one coordinate cuts at most 20 or 25 pairs, respectively. This gives the displayed ordinary bound. For d=1 counting words requires width four. For d=2 a fixed-coordinate perfect matching in a width-four cube gives at most eight mutually nonadjacent words, while the even half in width five supports at least ten.

## Twelve short seeds and an exact eighteen-column period

All constructions below have ten words; use any nine for q=9. Rows are named points, columns are cuts.
- Distances 1 and 2 use ten distinct four-bit words and ten even five-bit words.
- Distances 3,4 use ten words of the seven-bit Hamming code and then its parity extension. In the Hamming code, label the seven positions by the nonzero three-bit vectors and keep words with label XOR zero; weights one and two are therefore impossible.
- Distances 5,6 use the order-twelve normalized Paley Hadamard, deleting the initial constant column for distance six, and one further column for distance five. This Paley matrix has +1 first row and column, and lower block χ(i−j) off-diagonal and −1 on the diagonal over F₁₁. Orthogonality follows by summing the Legendre-character correlation (or can be checked by the replay).
- Distances 7,8 use ten words of the length-15 binary simplex and puncture one for distance seven.
- For distance 10, on {∞}∪Z/9 use all translates of the two cuts {∞,0,1,2,4} and {∞,0,1,4,6}. Their nonzero unoriented difference vectors on Z/9 are (2,2,1,1) and (1,1,2,2). Each pair of finite labels is separated exactly ten times: the finite labels each belong to eight cuts and occur jointly in three. An infinity–finite pair is separated in 18−8=10 cuts. Puncture one cut for distance nine.
- Distances 11,12 use the order-24 Hadamard obtained by tensoring the order-12 matrix with the order-two Hadamard. Among rows and their negatives, twelve have +1 in the first two positions. Delete those two positions; the resulting ten selected words have width 22 and distance 12. Puncture once more for distance 11.

Thus the sharp lengths at distances 3 through 12 are 7,8,10,11,14,15,17,18,21,22. Concatenate the eighteen-column distance-ten seed to reach every larger d without changing the rounding residue. This is why neither the solitary width-four nor width-five exception repeats periodically.

## The hidden budget

Put W=2^(q−2). Exactly Wt units of top-XOR ambiguity are possible iff
```
n ≥ Wt + L_q(max(d−Wt/2,0)),       t=0,1,2,...
```
The kernel decomposition peels off the two opposite parity banks; every bank pays W/2 of distance on each pair. Thus the above ordinary width calculation settles the hidden budget at every width and distance, with its two exceptional residual cases 1 and 2. In particular for **ten** named words at distance 130, one hidden unit of size 256 leaves residual distance two and needs width **261**, not the width 260 suggested by the raw cut bound. At distance 131 the residual distance three costs seven columns, hence width 263. All proper anchored XORs are kept; this is not a claim under the pair table alone.

## Replay of the actual seeds

```js
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
const seq=n=>Array.from({length:n},(_,i)=>i);
const hd=seq(128).filter(x=>seq(7).reduce((t,j)=>t^((x>>j&1)?j+1:0),0)===0).slice(0,10).map(x=>seq(7).map(j=>x>>j&1));
const ext=hd.map(v=>[...v,v.reduce((a,x)=>a^x,0)]);
const chi=t=>t===0?0:[1,3,4,5,9].includes((t+11)%11)?1:-1;
const H=seq(12).map(i=>seq(12).map(j=>i*j===0?1:i===j?-1:chi(i-j)));
const H24=seq(24).map(i=>seq(24).map(j=>H[i>>1][j>>1]*(i&j&1?-1:1)));
const H12short=H.slice(0,10).map(v=>v.slice(1));
const H24short=H24.flatMap(v=>[v,v.map(x=>-x)]).filter(v=>v[0]===1&&v[1]===1).slice(0,10).map(v=>v.slice(2));
const orbit=[[0,1,2,4],[0,1,4,6]].flatMap(A=>seq(9).map(t=>new Set([9,...A.map(x=>(x+t)%9)])));
const cyc=seq(10).map(i=>orbit.map(P=>+P.has(i)));
const simp=seq(10).map(x=>seq(15).map(y=>pop(x&(y+1))&1));
const seed=[[1,seq(10).map(i=>seq(4).map(j=>i>>j&1)),4],
 [2,seq(32).filter(i=>pop(i)%2===0).slice(0,10).map(i=>seq(5).map(j=>i>>j&1)),5],
 [3,hd,7],[4,ext,8],[5,H12short.map(v=>v.slice(1)),10],[6,H12short,11],
 [7,simp.map(v=>v.slice(1)),14],[8,simp,15],
 [9,cyc.map(v=>v.slice(1)),17],[10,cyc,18],
 [11,H24short.map(v=>v.slice(1)),21],[12,H24short,22]];
for(const [d,R,n] of seed){
 if(R.length!==10||R.some(a=>a.length!==n))throw Error([d,n]);
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(R[i].filter((x,k)=>x!==R[j][k]).length<d)throw Error([d,i,j]);
}

```

The result concerns finite labelled cube orbits, not global gluing.
