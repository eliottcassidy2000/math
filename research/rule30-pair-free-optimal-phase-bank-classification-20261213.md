# All optimal pair-free Rule 30 phase banks

Start with the [multicolumn phase-bank atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/727b54b6ac807ebe1c7105bca02ae153de078da5/concepts/cross-fold-seams/rule30-multicolumn-phase-bank.md) and [Shannon's one-cell premium](https://github.com/eliottcassidy2000/math/commit/f838de26476b8b17c7c7983f2fed2af9aa339e4e). The carriers are the two pure unknown-phase Rule 30 states described there. No wall is included. At any of eight registers we may use arbitrarily many distinct physical cells, but cannot use both spatial parities at a register. Let d_i denote the even-minus-odd count at register i, D their sum, and N=sum|d_i|. The worst separation is (N−B)/2 with B=max_i|−D+2(d_i+d_(i−1))|.

For a required integer separation h≥1, the optimum is N=2h if 4 divides h, otherwise N=2h+1. **There are exactly two optimal imbalance vectors in the first case and exactly sixteen in the second**, with physical placements within a register left free. Thus for e errors and s erasures take h=2e+s+1; the pair-free premium can disappear for appropriate s, and it is always one for errors alone.

## Proof and full classification

Complementary checker phases force at least 2h cells. At equality, vanishing bias forces D=0 (sum the eight signed biases), and then d_i=c(−1)^i; pair-free implies N=8|c|. This gives exactly two orientations at permitted size.

At N=2h+1 the signed biases are bounded in magnitude by one. Their sum is −4D, so |D|≤2; as D has the same odd parity as N, D is 1 or −1. By negating the vector reduce to D=1. Then every adjacent sum is 0 or 1 and there are precisely two ones, since the adjacent sums total 2. Their registers have opposite parity: the alternating sum of the adjacent sums is identically zero. Fixing the positions of these two marks determines d up to adding an alternating vector. A particular solution is an alternating run of 1,−1,...,1 on the odd-length circular arc from one mark to just before the other, and zero elsewhere. At starting register a and odd length L,
```
d_(a+j) = (−1)^j (c + 1[j<L]),  j=0,...,7.
```
If c<0, use the complementary odd arc starting at a+L and replace c by −c−1. We can therefore assume c≥0, forcing c=floor(N/8) and L=N mod 8. Conversely every shift is valid with D=1 and bias one. The eight shifts are distinct: the nonempty proper consecutive arc where |d_i|=c+1 determines its own start. Negating gives the disjoint eight D=−1 vectors. This proves both existence and uniqueness among those forms.

With finite availability A_i,B_i at the two spatial parities, simply discard vectors demanding too many cells. For each surviving vector, physical placement count is the product of the corresponding registerwise binomial choices, and the least price takes the cheapest cells at each prescribed register and parity. This does not price larger banks if no optimal vector fits.

Replay: 2,485,808 signed imbalance vectors of exact sizes 2 through 11 agree with the bias formula and classification.

```js
function signatures(N){
 const ans=new Set;
 if(N%8===0){for(const q of [-1,1])ans.add(Array.from({length:8},(_,i)=>q*(i%2?-1:1)*N/8).join());return ans;}
 if((N&1)===0)return ans;
 const c=N>>3,L=N&7;
 for(let a=0;a<8;a++)for(const s of [-1,1])
  ans.add(Array.from({length:8},(_,i)=>{const j=(i-a+8)&7;return s*(j%2?-1:1)*(c+(j<L));}).join());
 return ans;
}
let tests=0,counts=[];
for(let N=2;N<=11;N++){
 const target=Math.floor(N/2),G=signatures(N),a=[];
 const loop=(j,left)=>{
  if(j===8){if(left)return;tests++;const D=a.reduce((p,x)=>p+x,0),B=Math.max(...a.map((x,i)=>Math.abs(-D+2*(x+a[(i+7)&7]))));
   const good=B<=N-2*target;if(good!==G.has(a.join()))throw Error([N,a,B]);return;}
  for(let i=-left;i<=left;i++){a[j]=i;loop(j+1,left-Math.abs(i));}
 };loop(0,N);counts.push([N,G.size]);
}
console.log({tests,counts});
```
