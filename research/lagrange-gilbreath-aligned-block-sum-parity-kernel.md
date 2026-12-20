# Preserving block sums is not the same as flipping whole blocks

[Euclid's aligned block fence](https://github.com/eliottcassidy2000/math/blob/3770ed7dd75eef37b5508b4fb0dcb7ed1c6b0c81/research/euclid-gilbreath-aligned-dyadic-parity-block-fence.md) flips every parity bit in each selected dyadic block. A measured block **sum** instead only forces even parity of the changed sites within that block; it does not tie all the bits. The two observation models agree at block width two and diverge thereafter.

## All depths

Let N>d, let P=2^m≥d divide N, and partition the raw positions into aligned blocks of width B=2^s dividing P. The parity alias preserves every block sum modulo two and gives the same depth-d parity row. It repeats a P-period because D^P=1+S^P. Its first P entries are precisely the evaluations of the first d Boolean Pascal monomials (numerical masks k<d). Indeed D removes one binomial index, and the finite D^d recurrence determines a word from its first d entries.

Summing over the low s bits kills all monomials except those containing all s low bits. Independence of the remaining high-bit monomials then forces exactly those coefficients to vanish. Thus the constrained code consists of monomials with k<d and k mod B≠B−1, and its dimension is d−floor(d/B). If the code is nonzero and r is the largest popcount of an allowed k, its minimum global weight is N/2^r: every degree-r Boolean polynomial on m bits has minimum nonzero weight at least 2^(m−r) by the standard two-half induction, and a permitted monomial of degree r attains it. In that induction the two halves have degree at most r, and their difference degree at most r−1; if equal, double the half weight; if different, add their weights and bound by the weight of their difference.

The allowed even switch masks can be realized by two positive **integer** gap tapes with the identical block sums: start with all 2s and turn half of the marked entries in each block into 1s and half into 3s. This does not assert a realization on a specified prime tape or preservation of the integer seed.

## Row 110 on the 262,144-site fixture

| Block width | Minimum changed sites | Minimum phases |
|---:|---:|---:|
| 2 | 8,192 | 96 |
| 4 | 8,192 | 416 |
| 8 | 8,192 | 1,056 |
| 16 | 8,192 | 2,336 |
| 32 | 8,192 | 5,216 |
| 64 | 4,096 | 64 |
| 128 | 4,096 | 192 |

For B≤16 the phase count is 160B−224. To see this, the cyclic support polynomial of a minimum (weight-four) period must be divisible by (1+X)^18. Modulo (1+X)^16=X^16+1 requires even support in each residue mod 16. For B≤16 the four sites must therefore use two different residues r,s in the same B-bin of a 16-slot layer, reused in two different layers q1,q2. Coefficients of (X+1)^16 and (X+1)^17 are tested by the bit-4 and bit-4-times-bit-0 sums. The former vanishes automatically. If q1,q2 have equal parity all r,s work (12 layer pairs); for opposite parity r,s must have equal parity (16 layer pairs). This gives (16/B)[12 C(B,2)+32 C(B/2,2)].

For B=32, four sites may occupy one block (224 phases: four blocks times 56 equal-parity residue pairs) or two blocks. Four occurrences of one low-nibble residue give 16·6=96 choices. If two different residues are used and both appear in each block, there are 6·(64·4+56·8)=4,224 choices, by the same two bit checks. If each block contains both copies of just one residue, the residues must have the same parity; there are 12·56=672. B=64,128 use two sites with the same low five bits and inside the same measured block, yielding 64 and 192. The freely placed adjacent-pair phase count 189 of [Neményi](https://github.com/eliottcassidy2000/math/blob/eb4897e6b0af79bdd142c2094bd6311a2ada27e1/research/nemenyi-gilbreath-sharp-mixed-adjacent-pair-parity-alias.md) is a different matching constraint.

The replay below groups all unordered pairs by their combined seed and block-check syndrome. A four-set is counted three times (its three pair partitions); for the weight-two cases count the zero pair syndrome directly.

```js
function check(){
const P=128,D=110;
function syndrome(i){
 let x=1n<<BigInt(i);
 for(let t=0;t<D;t++)x=(x^(x>>1n))&((1n<<BigInt(P-t-1))-1n);
 return x;
}
const S=Array.from({length:P},(_,i)=>syndrome(i)),tab=[];
for(const B of [2,4,8,16,32,64,128]){
 const map=new Map();let two=0,four=0;
 for(let a=0;a<P;a++)for(let b=a+1;b<P;b++){
 const s=S[a]^S[b]^(1n<<BigInt(18+(a/B|0)))^(1n<<BigInt(18+(b/B|0)));
 if(s===0n)two++;
 let l=map.get(s);if(!l)map.set(s,l=[]);l.push([a,b]);
 }
 const classes={};
 for(const pairs of map.values())for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
 const [a,b]=pairs[i],[c,d]=pairs[j];
 if(new Set([a,b,c,d]).size!==4)continue;
 four++;
 const groups=new Set([a,b,c,d].map(v=>v/B|0)).size;classes[groups]=(classes[groups]??0)+1;
 }
 tab.push([B,two||four/3,two?2:4,two,four/3,Object.fromEntries(Object.entries(classes).map(([i,n])=>[i,n/3]))]);
}
return tab;}
const a=check();if(a.map(x=>x[1]).join()!=="96,416,1056,2336,5216,64,192")throw Error(a);
```
