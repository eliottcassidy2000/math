# Odd-power Collatz banks one step past optimum: removing the logarithmic loss

The [one-extra-step classification](https://github.com/eliottcassidy2000/each-problem/commit/e869fae750c005f7cd8e438f8fc1995666e7fa42) distinguishes two regimes. Retain q=v₂(a+1), D=2^q, P=3^q and j least with D·2^j>P. Put M=2^(j+1). When DM>3P, the minimum number of fixed positive odd exponents guaranteeing that some tested power drops by time q+j+1 for every sufficiently large base of depth q is **Θ(2^j/j)**. More explicitly it lies between ceil(2^j/(j+1)) and min(2^j,32·2^j/j). The nonhelpful regime DM<3P is unchanged: the exact minimum remains 2^(j−1). This is a finite first-crossing theorem only.

## The good set is a cube star in named addresses

Identify the odd exponent group G=(Z/M)×, of size 2^j. Use the reference base D−1, whose odd powers cover the depth-q rail modulo DM, and write K for the good exponents of the reference. In the helpful regime let k₀ be the good all-even tail and k_e the good tail with exactly one odd move after e halvings, 1≤e≤j. The first-spill values differ from the all-even spill by numbers of valuation exactly e: the all-even spill is zero mod M and each one-odd spill obeys 3y+2^e=0 mod M. By the elementary identity v₂((D−1)^k−(D−1)^l)=q+v₂(k−l), this gives v₂(k_e/k₀−1)=e modulo M.

Set s_e=k_e/k₀ in G. The map from binary subsets to products of chosen s_e is bijective. Indeed if two subsets are different, take the least differing e. Modulo 2^(e+1), later differing factors are 1 and the exceptional factor or its inverse is not 1. Cancel common factors, using commutativity. This proves injectivity, and both sets have size 2^j. Thus K/k₀ consists of the zero address and the j individual coordinate moves. A binary cover in which every address is a selected address or arises by adding a single missing coordinate supplies a translate cover B(K/k₀)=G. Test the exponent k₀/b for every b∈B: a base with mark s=b u then has tested mark s·k₀/b=k₀u∈K. This does not assume that arbitrary products are bitwise XOR.

## A one-sided binary cover of density ≤32/j

At each stage with m remaining coordinates and m≥8, remove a block of L=floor(m/4). On that block choose 2^h−1 active positions, where 2^h is the largest power of two at most L+1. Label them by the nonzero h-bit vectors. For a word take the XOR syndrome of its active one labels. A block is success if its syndrome is zero or if the coordinate labeled by its nonzero syndrome is one. In those cases one may leave the block alone or delete that single one to achieve syndrome zero.

On a uniform block, syndrome-zero density is 2^(−h)≤8/m. Pair every syndrome-zero word with the word obtained by toggling any specified coordinate. Because the h-bit columns other than that coordinate still span (h≥2), that bit is balanced on the syndrome-zero class. Equivalently, for any fixed nonzero syndrome, the corresponding correction bit is balanced; thus failure probability is at most 1/2. **For h=1** the sole active bit is itself the syndrome, so failure probability is zero instead. Blocks use disjoint coordinates.

Select the words whose first non-failing block has zero syndrome, plus those failing every block before the terminal remainder. Every unselected word has a successful block and deleting its correcting one reaches a selected word with all earlier failures unchanged. If m_i is the number remaining before step i (starting at i=0), then m_i≥(3/4)^i j. Consequently the total selected density before the terminal remainder is at most Σ_i 2^(−i)·8/m_i≤24/j. If the loop ends at step t, m_t<8 and terminal density ≤2^(−t)≤(3/4)^t≤8/j. The lower bound counts translates of size j+1. A size cutoff for positive bases may be inherited directly from the one-extra-step proof because a^k≥a.

## Exact checks on physical exponent classes

The replay uses only finite residue arithmetic, with no assumptions about the later orbit. It tests all helpful depths q between 2 and 22, covering 14,188 base marks. The construction prioritizes scaling, not the optimum on tiny rungs (e.g. the previous size-two bank at q=4 is smaller).

```js
function masks(j){
  const blocks=[];
  let off=0,m=j;
  while(m>=8){
    const size=Math.floor(m/4),h=Math.floor(Math.log2(size+1));
    blocks.push([off,(1<<h)-1]);off+=size;m-=size;
  }
  const chosen=[];
  for(let x=0;x<1<<j;x++){
    let keep=true;
    for(const [off,active] of blocks){
      let s=0;for(let i=1;i<=active;i++)if(x>>(off+i-1)&1)s^=i;
      if(!s)break;
      if(x>>(off+s-1)&1){keep=false;break;}
    }
    if(keep)chosen.push(x);
  }
  return chosen;
}
function modPow(a,k,m){let x=1n;while(k){if(k&1n)x=x*a%m;a=a*a%m;k>>=1n;}return x;}
function test(q){
 let D=1n<<BigInt(q),P=3n**BigInt(q),j=1;
 while((D<<BigInt(j))<=P)j++;
 const M=1n<<BigInt(j+1);
 if(D*M<3n*P)return;
 const K=[],word=[];
 for(let k=1n;k<M;k+=2n){
    const u=(modPow(D-1n,k,D*M)+1n)/D,y=(P*u-1n)%M;
    if(!y){K.push(k);word[0]=k;}
    else if((y&-y)!==0n&&(3n*y+(y&-y))%M===0n){
      K.push(k);word[Math.log2(Number(y&-y))]=k;
    }
 }
 if(K.length!==j+1||word.filter(x=>x!==undefined).length!==j+1)throw Error('shell bank');
 // Euler's exponent is used only for inversion of explicitly named odd residues.
 const inv=k=>modPow(k,(M>>1n)-1n,M),S=word.slice(1).map(k=>k*inv(word[0])%M);
 const product=Array(1<<j).fill(1n);
 for(let x=1;x<1<<j;x++){const b=x&-x;product[x]=product[x^b]*S[Math.log2(b)]%M;}
 if(new Set(product).size!==product.length)throw Error('addresses');
 const Kset=new Set(K),bank=masks(j).map(x=>word[0]*inv(product[x])%M);
 const covered=new Set();
 for(const k of bank)for(const g of Kset)covered.add(g*inv(k)%M);
 if(covered.size!==(1<<j))throw Error('not a cover');
 return {q,j,size:bank.length,total:1<<j};
}
for(let q=2;q<=22;q++){const result=test(q);if(result)console.log(result);}
```

Three archive connections: [joint midpoint orbit](https://github.com/eliottcassidy2000/each-problem/commit/33c33d025d32939ddeb003de89634d59d9f08fca) keeps divisibility layers rather than only marginal coverage; [hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) motivate separate blocks, but here independence follows literally from disjoint binary addresses; [signed power shadows](https://github.com/eliottcassidy2000/math/commit/e9b47f2e581bffc92ea2326eab6f42ea1b6c5ef3) warn against treating power samples as independent orbit trials. We instead construct a deterministic cover of their shared finite rail.
