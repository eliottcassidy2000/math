# Rule30 deficit three also survives depth ten

Extend [the depth-eight/nine verification](https://github.com/eliottcassidy2000/math/blob/373213b92e88f8daf1eb651ea0906ccd81c525b6/research/lagrange-rule30-deficit-three-depth-eight-nine-surviving-branch.md). The literal width66 scan word
`000000000000000010000110111011011100100000010000011111101000010011`
has exactly 1,048,573 = 4^10−3 actual left-wall prehistories of depth ten. Leading zero symbols are part of the physical word and must not be dropped. Immediate predecessor branch counts are (262141,262144,262144,262144). This is another one-defective-three-full branch realization, not a general recursive compiler and not a shortest-width claim. It was found by a mass-prioritized search, then independently verified below without relying on that search.

```js
const w="000000000000000010000110111011011100100000010000011111101000010011",k=10,M=(1n<<BigInt(w.length))-1n,Y=BigInt("0b"+w);
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
let counts=Array(k+1).fill(0);
function visit(s,j){counts[j]++;if(j===k){let z=BigInt("0b"+s);for(let i=0;i<k;i++)z=((z<<2n)^(z|(z<<1n)))&M;if(z!==Y)throw Error("forward");return 1}
 let n=0;for(let t of pre(s))n+=visit(t,j+1);return n}
counts[0]=1;let branches=pre(w).map(s=>visit(s,1));
if(String(counts)!=="1,4,16,64,256,1024,4096,16384,65536,262144,1048573"||String(branches)!=="262141,262144,262144,262144")throw Error("count");
```

Every precursor is counted exactly once: its forward image at each depth is unique, and each inverse guess produces a distinct physical predecessor if accepted. The direct inverse recursion plus forward replay verifies all 1,048,573 deepest words. Together with the preceding note this establishes deficit-three survival through depth ten, despite permanent deficits one, two and four. The central column and all-depth survival remain open.
