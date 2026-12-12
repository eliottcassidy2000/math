# Sharp weighted nonlinear probes with arbitrarily many square-zero marks

Over F₂, take one mark of long dyadic cutoff D, s marks of equal cutoff P, and r square-zero marks. Retain the individually one-parameter-visible monomials, meaning weighted degree strictly below D with weights D divided by each input cutoff. For **every r≥0 and dyadic D≥P**, the exact minimum one-variable cutoff is
```
D [ binom(s+P−1,s) + r·binom(s+P/2−1,s) ]
```
in the following new mixed families: P=4 and 1≤s≤7; P=8 and 1≤s≤5. It also holds for any dyadic P≥2 with s=1. The proof reduces the unbounded square-zero population to a finite, simultaneous two-height jet test on the s fixed short coordinates.

This complements [Euler's exact monomial long-mark stabilization](https://github.com/eliottcassidy2000/math/commit/5241cb129c81ed27ac1219745d823b2782cfa482) and [Kaczynski's nonlinear long-mark lift](https://github.com/eliottcassidy2000/math/commit/6e027dc5c9d4b7f92909876043be158dae525442). Neither equal-cutoff monomial tags nor merely the existence of an optimal large short jet implies the necessary two-height certificate.

## The two-height lift

Set N=binom(s+P−1,s) and H=binom(s+P/2−1,s). Choose s polynomials f_i in F₂[u] satisfying both tests:
1. their monomial products of total degree <P form a basis modulo u^N;
2. their monomial products of total degree <P/2 form a basis modulo u^H.

Append r short jets g_j=u^(N+jH), for j=0,…,r−1, and put M=N+rH. Use the P-normalized short weights 1 for the f_i and P/2 for the g_j. Then the short-address products of weight <P are exactly the old products and one g_j times an old product of degree <P/2. Two g factors have weight at least P and cannot appear. Ordered by their blocks [0,N), [N,N+H), …, these families have a triangular coefficient matrix modulo u^M: each later family starts in its own block and its leading H coefficients give the second test. The first family gives the first test in its leading N coefficients. Hence the entire set is a basis. Notice the role of the *same f_i* in both tests; an unrelated smaller witness cannot be substituted.

Now send the long mark to u^M, each cutoff-P short mark to u^(MD/P)f_i, and each square-zero mark to u^(MD/2)g_j, modulo u^(DM). Input nilpotences are respected by valuation, and all words of weight ≥D vanish. To prove that visible words do not cancel, use the first weighted degree with nonzero coefficients. Its leading block of width M is a subset of the proved jet basis, since the long exponent is uniquely determined by weight and short address. Higher weighted degrees do not yet enter that block.

At weight D−1, every short address of weight <P occurs, filled out by the long mark. Thus there are M independent top-weight words. For any target cutoff B, nilpotence requires variable valuation at least B divided by its input cutoff. Hence the images of those words lie in the suffix of length floor(B/D), forcing B≥DM. This shows optimality among all polynomial substitutions, not merely valuations or monomials.

## Exact short-jet certificates

For s=1 take f_1=u, which works at every dyadic P. For P=4 the lower test is especially simple: require f_i ≡ u^i mod u^(s+1), then search only higher coefficients for the degree-three basis. For P=8, keep a working P=4 tuple modulo u^H and vary only higher coefficients until the degree-seven basis succeeds. The literal masks in the replay verify both tests over the original field, without a genericity or field-extension hypothesis.

Examples: for (D,4,4,2,…,2) the exact target is D(10+3r); for (D,8,8,8,2,…,2) it is D(120+20r). These are statements about a marked finite coefficient model only. They do not assert existence of the two-height certificates in every size, or descent for an absolute shtuka.

## Archive ledger

- [March triangular tiling codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c): the preserved register here is the first active weight block. Dropping it would merge products from different weighted degrees, despite knowing the same output length.
- [Summer repeated-root Artin jet freeness](https://github.com/eliottcassidy2000/math/commit/7e44c5141b336c8b67fd5748a65cccaada3115a9): checking freeness in the full jet is not a substitute for checking its prescribed truncation; the two ranks are checked separately.
- [October audited triangular growth blocks](https://github.com/eliottcassidy2000/math/commit/64afe74cdd0c58c897aa380d2de5fe2b5910ec2c): the filtration is respected by explicit order of blocks, rather than a dimension-only count.

## Standalone exact replay

```js
const examples=[
  {
    "P": 4,
    "s": 1,
    "N": 4,
    "F": [
      "2"
    ]
  },
  {
    "P": 4,
    "s": 2,
    "N": 10,
    "F": [
      "2",
      "384"
    ]
  },
  {
    "P": 4,
    "s": 3,
    "N": 20,
    "F": [
      "2",
      "f8f84",
      "854b8"
    ]
  },
  {
    "P": 4,
    "s": 4,
    "N": 35,
    "F": [
      "2",
      "aabf6884",
      "5a4663968",
      "648f538b0"
    ]
  },
  {
    "P": 4,
    "s": 5,
    "N": 56,
    "F": [
      "2",
      "f96d1d490a7984",
      "dddfc5670ddd08",
      "646c76b685dc10",
      "133e1b3dbd3c60"
    ]
  },
  {
    "P": 4,
    "s": 6,
    "N": 84,
    "F": [
      "2",
      "5e3bed9e044c228c13384",
      "a79a255dbb44b02425508",
      "ddfc5670ddd30c1f96d10",
      "d3c63ad646c76b685dc20",
      "d2ee2c1d07d93dc133e40"
    ]
  },
  {
    "P": 4,
    "s": 7,
    "N": 120,
    "F": [
      "2",
      "4854bf904f8f801e3433a02de23204",
      "520598fcef5d3cb9eb062bc72cc008",
      "180768653f087064d5c89362ca0710",
      "498a2f7b451f947f21319d5c55c420",
      "5ac150aabf688799635d061e8ea040",
      "f1649e48f538ae0a2a116da4663980"
    ]
  },
  {
    "P": 8,
    "s": 1,
    "N": 8,
    "F": [
      "2"
    ]
  },
  {
    "P": 8,
    "s": 2,
    "N": 36,
    "F": [
      "2",
      "f99b8b784"
    ]
  },
  {
    "P": 8,
    "s": 3,
    "N": 120,
    "F": [
      "2",
      "8db45004741db14e6f193557ff8f84",
      "bf1e76fdff240945dbde26e9f854b8"
    ]
  },
  {
    "P": 8,
    "s": 4,
    "N": 330,
    "F": [
      "2",
      "3c456bdccd72558b3a119e4a521f2923fb338d490b243d4a54cc971e615e311dcf252668b30aabf6884",
      "37e72d07a71e20598de56acffb39fbc6cc185f12018a357ec746dc915449181beea4fc46ae5a4663968",
      "2941e766df0aa85538a45fd7fc855dc48ac22da59dcda0e1eb0d887fb470cb6e7847ab1c63e48f538b0"
    ]
  },
  {
    "P": 8,
    "s": 5,
    "N": 792,
    "F": [
      "2",
      "1fed76a302e470c566c48b2d811ec7fcc240421d5286c7458ecc2259afb7c9b0d0b9106a9379c568ffbab195624644fb7c216c6236c1e995ac310ffb6defa352dfc284001db993d7200ca914bbcb62cd2db29ddb247f5a7edd743756f96d1d490a7984",
      "4c5c0fa689ce4fdafebd00e5e8a5ae99b5bf408992de6f54f19c347620fe40228043337275aac554006ac9c54ad8c0597bf349555e9d177e2c59760d3e813a55651591a9fbad95d51e45e4a9e894dde0c95ef6688cc077313993384bdddfc5670ddd08",
      "5b9a6acd5c5c40acd68a83fdf5d54d0a77d0dba46563b2b13b142dfef2b1eaf72078b1eeaf4953b10307cecd5d993391dbc7c20d6a98bc697ee5deec1a1103b79b71b5acd0634973ae9e5b8db7697752f5ce0d29bd78fcbca4e75b47646c76b685dc10",
      "b83f3e6ff016602c1e842dc158720193421e66f61d01b3dced05fa57905cb9a9e4d60b294796a2106b57adca2d8ba1ff45d9b8ee6f4d5a11e642c53dea77eed52f2a18b9438d6f27c5b42ff609ca6dfb1997322bcc4815fd2a88aa90133e1b3dbd3c60"
    ]
  }
];
function audit({P,s,N,F}){
 const half=(h,k)=>{let n=1;for(let i=1;i<=k;i++)n=n*(h-k+i)/i;return n;};
 const H=half(s+P/2-1,s),r=3,M=N+r*H;
 const bit=i=>1n<<BigInt(i),A=F.map(x=>BigInt('0x'+x)),lim=bit(M)-1n;
 function mul(a,b){let z=0n;while(b){if(b&1n)z^=a;a=(a<<1n)&lim;b>>=1n;}return z;}
 const powers=A.map(a=>{const C=[1n];for(let j=1;j<P;j++)C.push(mul(C[j-1],a));return C;});
 const B=[],C=[];
 function visit(i,left,z){if(i===s){B.push(z);if(P-1-left<P/2)C.push(z);return;}
  for(let j=0;j<=left;j++)visit(i+1,left-j,mul(z,powers[i][j]));}
 visit(0,P-1,1n);
 function rank(L,n){const piv=Array(n).fill(0n);let k=0;const mask=bit(n)-1n;for(let x of L){x&=mask;
   for(let j=0;j<n&&x;j++)if(x&bit(j)){if(piv[j])x^=piv[j];else{piv[j]=x;k++;break;}}
  }return k;
 }
 const joined=B.concat(Array.from({length:r},(_,i)=>C.map(x=>x<<BigInt(N+i*H))).flat());
 if(B.length!==N||C.length!==H||rank(B,N)!==N||rank(C,H)!==H||rank(joined,M)!==M)throw Error("rank");
 return {P,s,N,H,M};
}
console.log(examples.map(audit));
```
