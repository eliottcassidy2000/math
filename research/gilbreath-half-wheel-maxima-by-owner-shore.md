# Which quadratic shore can attain the half-wheel maximum?

Let χ(2)=χ(3)=1 and exactly one of χ(5),χ(7) be −1. Write n=(p−1)/2. For the width-eight alternating/full stem, choose in advance whether all full continuation marks must be square or nonsquare, while leaving the prefix ratio free. The exact maximum for **each** mark shore is n−1 except for these ten primes. The table gives the amount subtracted from n:

| p | square marks | nonsquare marks |
| ---: | ---: | ---: |
| 47 | 2 | 1 |
| 71 | 2 | 1 |
| 167 | 2 | 2 |
| 191 | 1 | 2 |
| 193 | 1 | 2 |
| 239 | 2 | 1 |
| 241 | 2 | 2 |
| 337 | 2 | 2 |
| 359 | 1 | 2 |
| 2111 | 2 | 1 |

In particular seven of these primes allow the unrestricted maximum on only one shore. This refines the [unrestricted three-exception theorem](https://github.com/eliottcassidy2000/math/blob/f4fad0f4b0f8611798126a6b8e3a36834798a170/research/littlewood-gilbreath-full-wheel-exact-quadratic-lane-maxima.md). It is not a classification outside the two one-nonsquare lanes.

## Nine character tests separate the owner shore

Normalize K=1 and put c=C/K, F=c+5, and y=1/F. For F≠0 the eight middle-block addresses are −jF, j=1,…,8. They contain exactly one element outside their majority shore, which has sign χ(−1)χ(y). The preceding eight addresses divided by −F are
```
L_i(y) = 16−i + (44−ceil(i/2)−5(16−i)) y, 0≤i≤7.
```
Prescribe the desired mark shore by prescribing the appropriate sign of χ(y), and require every L_i(y) to have sign +1. The nine linear forms y,L_0,…,L_7 have distinct roots (including modulo every p>1152, since intercepts and slopes bound the nonzero determinants by 1152). Expand the product of their nine sign indicators. [Weil's complete character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives the count as p/512+O(√p), with an explicit error at most 1793√p/512+9; the 1793 is Σ_(s≥1) binom(9,s)(s−1). The count is positive at every eligible p>3,300,000, for **both** prescribed signs. Outside these clean sign tests, a ratio with exactly one stem cell on the opposite shore can only have an earlier address equal to zero or equal to the known singleton, or have F=0. These add at most 17 ratios, so the same main term counts all ratios attaining n−1 by this single-shore construction, for each prescribed sign.

## Exact conversion from prefix hits to private marks

If the opposite shore has m stem residues, all marks in the chosen shore except their m preimages under the unique nonsquare multiplier give n−m indispensable arms for m≤6. At most six deleted marks cannot destroy coverage of a same-shore address with seven possible parents. Each chosen mark hits exactly one opposite-shore cell, and that cell is private. Conversely a larger bank of r>n−m marks on this shore leaves at most m−1 marks out; every same-shore cell has at least two parents for m≤6, so cannot serve as a private witness. There are only n−m opposite-shore private cells available. This proves the exact maximum for that ratio and prescribed shore. The universal [half-minus-one cap](https://github.com/eliottcassidy2000/math/blob/7c78ea35823e071ceed8152ea7bfd7e7ce6e76b3/research/gilbreath-full-wheel-sharp-half-minus-one-private-cap.md) also excludes a zero minimum. K=0 permits only one full footprint. The replay checks signs at all eligible primes through 3.3 million, then scans both prefix shores directly at the 17 primes where the clean sign tests do not find both. The usual CRT lift and wheel isolation put every displayed optimal bank on a positive legal integer stem without adding another obstructing wheel.

## When every unrestricted maximizer is single-shore

There is a simple sufficient condition for this stronger conclusion, beyond the examples. If p>4095 and J={1,2,3,4,6,8} generates the square subgroup, every optimal n−1 bank lies in one shore. In the [two-route inequality](https://github.com/eliottcassidy2000/math/blob/22a4a2750fbe3d184139bb7444a0129d0013588f/research/gilbreath-full-wheel-241-exact-maximum-118.md), |JS|−|S|≤6 for a mark bank S of that size. [Kneser](https://arxiv.org/abs/1303.3539) implies growth at least min(5,n−|X|) on a nonempty part X of a shore: any proper stabilizer of order at least five is crossed by J, while in stabilizers of orders 2 through 4 the four residues 1,2,4,8 are distinct modulo the stabilizer. Otherwise p would divide 2^jt−1 with 1≤j≤3, t≤4. The trivial stabilizer gives five directly. If both shores occur, the smaller part grows by at least five and the larger part by at least two, contradiction. Consequently in this generative sector the two p/512 asymptotics enumerate all optimal normalized ratio/bank pairs, not only an explicit subset of them: at a winning ratio the one missing owner is forced.

## Archive scope

The atlas's [prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) warns to distinguish a closed wheel budget from actual prime gaps. The [coset-blind seam pair](https://github.com/eliottcassidy2000/math/commit/8e6e72f3a51ab690dbfdfbbd198401e5c5710c76) suggests conditioning on each named shore, the [quadratic/cubic isogeny cosets](https://github.com/eliottcassidy2000/math/commit/66d29934591fe6da2449c8a0179cc5e34b32802d) motivate keeping the extra sign separate from existing tests, and the [Kneser–Cayley comparison](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) motivates translating an entire shore by a subgroup. None supplies the wheel construction. No conclusion about actual consecutive primes is claimed.

### Replay (Node.js)
```js

const M=3300000,A=new Uint8Array(M+1);
for(let i=2;i*i<=M;i++)if(!A[i])for(let j=i*i;j<=M;j+=i)A[j]=1;
function chi(a,b){a%=b;if(a<0)a+=b;let s=1;while(a){while((a&1)===0){a>>=1;const x=b&7;if(x===3||x===5)s=-s;}
 if((a&3)===3&&(b&3)===3)s=-s;const c=b%a;b=a;a=c;}return b===1?s:0}
const L=[[16,-36],[15,-32],[14,-27],[13,-23],[12,-18],[11,-14],[10,-9],[9,-5]],ex=[],nMiss=[];
let nv=0;
for(let p=11;p<=M;p+=2)if(!A[p]&&chi(2,p)===1&&chi(3,p)===1&&chi(5,p)!==chi(7,p)){
 nv++;let bits=0;
 for(let t=1;t<p&&bits!==3;t++){
  const b=chi(t,p)===1?1:2;if((bits&b)===0&&L.every(([a,l])=>chi(a+l*t,p)===1))bits|=b;
 }
 if(bits===3)continue;
 nMiss.push(p);let m=[17,17], cs=[-1,-1];
 const mod=x=>(x%p+p)%p;
 for(let c=0;c<p;c++){
  let x=0,S=[x];for(let i=0;i<16;i++){x=mod(x+c+(i<8?1-i%2:5));S.push(x)}
  const P=[...new Set(S.map(z=>mod(z-x)))].filter(Boolean),u=P.filter(z=>chi(z,p)===1).length;
  for(const [j,v] of [[0,u],[1,P.length-u]])if(v<m[j]){m[j]=v;cs[j]=c}
 }
 if(m[0]!==1||m[1]!==1)ex.push([p,...m,...cs]);
}

if(nv!==29601||nMiss.length!==17||JSON.stringify(ex)!=="[[47,1,2,23,0],[71,1,2,35,66],[167,2,2,39,36],[191,2,1,38,186],[193,2,1,17,188],[239,1,2,119,48],[241,2,2,8,19],[337,2,2,33,34],[359,2,1,91,354],[2111,1,2,238,47]]")throw Error("shore census");
```
