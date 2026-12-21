# All 31 allowed four-cell ternary words on actual consecutive primes

Following [the exact row-two language](https://github.com/eliottcassidy2000/math/blob/771f1b630a9e30f100b9d0b35d548177e82f97e0/research/shannon-gilbreath-two-shore-exact-binary-depth-three-language.md), I searched for genuine consecutive-prime windows that lie on that two-residue carrier, rather than arbitrary windows with the same output. Every one of the 31 possible four-cell ternary stencils has an unconditional actual witness. Thirty use the same height scale c=1 in half-gap units; the remaining word 0001 has c=5. The common drift M varies across blocks. This is a finite independently anchored tape bank, not an additive placement or Dickson proof.

For each witness, the five gaps are actual half-gaps, of form M+c(b_(i+1)-b_i), where b is binary. Thus the normalized row-two label is its exact integer difference divided by c. The four-cell all-zero word required six consecutive equally spaced primes; a segmented sieve found the block 121174811,...,121174961 of spacing 30. Its immediately preceding prime 121174783 also supplies the 1000 word at c=1. The scan through 20 million found the other 28 fixed-scale words and a variable-scale search through 30 million found all nonconstant words. The c=5 word starts 9843019, half-gaps (15,15,15,15,20).

## Exact witness bank
Records are [word,[root,M,c,half-gaps,end]].
```js
const B=[["0000",[121174811,15,1,[15,15,15,15,15],121174961]],["0001",[9843019,15,5,[15,15,15,15,20],9843179]],["0011",[3301,3,1,[3,3,3,2,3],3329]],["0012",[14741,3,1,[3,3,3,4,2],14771]],["0110",[151,3,1,[3,3,2,3,3],179]],["0111",[367,3,1,[3,3,2,3,4],397]],["0121",[727,3,1,[3,3,2,4,3],757]],["0122",[14747,3,1,[3,3,4,2,4],14779]],["1000",[121174783,15,1,[14,15,15,15,15],121174931]],["1001",[14737,3,1,[2,3,3,3,4],14767]],["1011",[359,3,1,[4,3,3,2,3],389]],["1012",[719,3,1,[4,3,3,2,4],751]],["1100",[14731,3,1,[3,2,3,3,3],14759]],["1101",[353,3,1,[3,4,3,3,2],383]],["1110",[349,3,1,[2,3,4,3,3],379]],["1111",[31,2,1,[3,2,1,2,3],53]],["1112",[13,2,1,[2,1,2,3,1],31]],["1121",[61,2,1,[3,2,1,3,2],83]],["1122",[17,2,1,[1,2,3,1,3],37]],["1210",[12473,3,1,[3,4,2,3,3],12503]],["1211",[733,3,1,[3,2,4,3,2],761]],["1221",[19,2,1,[2,3,1,3,2],41]],["1222",[1553,3,1,[3,4,2,4,2],1583]],["2100",[172969,3,1,[2,4,3,3,3],172999]],["2101",[2269,3,1,[2,4,3,3,2],2297]],["2111",[29,2,1,[1,3,2,1,2],47]],["2112",[59,2,1,[1,3,2,1,3],79]],["2210",[13151,3,1,[4,2,4,3,3],13183]],["2211",[23,2,1,[3,1,3,2,1],43]],["2221",[479,3,1,[4,2,4,2,3],509]],["2222",[114749,3,1,[4,2,4,2,4],114781]]];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true}
let expected=new Set;for(let s=0;s<32;s++)expected.add(Array.from({length:4},(_,i)=>(s>>i&1)+(s>>(i+1)&1)).join(""));
let tests=0;
for(let [w,[p,M,c,g,end]] of B){
 if(!expected.delete(w)||M<=c)throw Error(w);
 let last=0;for(let a of g){let b=(a-M)/c;if(!Number.isInteger(b)||Math.abs(b)>1||(b&&b===last))throw Error(w);if(b)last=b;}
 let y=g.slice(1).map((v,i)=>Math.abs(v-g[i])/c).join("");
 let pts=new Set([p]);let q=p;for(let a of g){q+=2*a;pts.add(q);}
 if(q!==end||y!==w)throw Error(w);
 for(let x=p;x<=end;x++){tests++;if(prime(x)!==pts.has(x))throw Error([w,x]);}
}
if(expected.size)throw Error([...expected]);
console.log(B.length,tests); // 31, 1249
```
Trial division verifies every integer in every interval and checks the six prescribed primes are exactly consecutive. The witness bank does not assert minimal roots, same wheel phase, or simultaneous prime occurrence. It gives a finite literal-language counterpart to [Littlewood's actual depth-32 binary words](https://github.com/eliottcassidy2000/math/blob/06a947060f805125e0eed866cedb9e91a7e95e9d/research/littlewood-gilbreath-exact-binary-full-shift-and-4096-prime-words.md), which did not require that all raw gaps come from the narrow two-shore carrier.
