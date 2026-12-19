# A shorter three-tile marker for every finite Rule 150 seed

[Gauss's all-seed construction](https://github.com/eliottcassidy2000/math/blob/0bcb89eec7945c3687d1d690c0b5eb958d620e7a/research/gauss-rule150-every-finite-seed-eventually-aperiodic-in-word-width.md) gives an aperiodic moving word of width 2S+1, with S the least dyadic integer larger than the normalized seed diameter D. Often the witness is shorter. View the zero-padded seed P as a cyclic word of length S. Let B be its least cyclic period, and let d₀ be the largest occupied site in its first period [0,B). Then there is a moving word of width

    K = 2S − d₀ + 1

which, on rows t=S q, occurs **if and only if** the singleton high row at q contains 111. Thus the entire spatial language is aperiodic at every width K or greater. For a cyclically primitive seed B=S, this improves the guaranteed width to 2S−D+1. The two-pulse seed {0,5}, for example, has guaranteed width 12 instead of 17.

## The phase exclusion

Write down three adjacent copies of the S-cell seed tile and take the word from offset d₀ through position 2S inclusive. It starts and ends in one. Three successive occupied high tiles produce it.

Conversely, any occurrence starts at a residue a of an occupied seed site, since its first bit is one. If a≥d₀, the word spans three consecutive high tiles. Its endpoints force the first and third to be occupied. The completely included middle tile must be occupied as well: every length-S subword of the test word is a rotation of the nonzero periodic seed tile. If a<d₀, the occurrence spans two high tiles, and its endpoints force both to be occupied. It must then coincide with the periodic seed tape starting at a, whereas the test word coincides with that same tape starting at d₀. Its length is >S, so the two cyclic phases are identical and a≡d₀ mod B. This is impossible for 0≤a<d₀<B. This resolves the unmarked-start obstruction without placing three ones at exactly the same residue.

The known singleton 111 law is the parity of v₂(q+1), not eventually periodic. An eventual language period in physical time would also give an eventual period on the sampled rows t=S q. Larger moving languages determine the smaller one by taking all prefixes, so all widths ≥K inherit aperiodicity. This is not an upper bound on the shortest aperiodic word in an unrestricted class.

## Sharpness in the cyclic-template class

Among words starting and ending in one that are taken from the periodic S-tile template and are required to detect exactly the high 111 event on the sampled rows, this length **is** minimal. For a shorter template word, reduce its starting phase modulo B. Its first one puts its new start at c≤d₀. Length at most 2S−d₀ then fits entirely in the first two adjacent tiles, since c+length−1≤2S−1. Such a word already occurs when the high row contains 11 without 111 (row 3 is an example), so it cannot detect the latter event. This restricted lower bound does not rule out a narrower word with some other mechanism or zero endpoints.

Archive connections: [the five shared phases](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) distinguish true aperiodicity from rare mismatches; [the Rule 30 moving-boundary adjoint](https://github.com/eliottcassidy2000/math/blob/a47b23aa7e64b665b48b1f2cf064a0f6c3231a40/research/rule30-moving-center-cuts-fibonacci-residue-kernel.md) separates the full carry from the cut-dependent endpoints; [the unique Gilbreath middle upgrade](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) shows why the first credible local tile count must still be checked against a same-phase alternative. The exclusion here is literal cyclic translation, not a numerical analogy.

## Replay

The script tests every normalized seed fitting eight bits on the first 24 coarse rows.

~~~js

function probe(P){
 const D=P.toString(2).length-1;
 let S=1;while(S<=D)S*=2;
 const bit=(p,i)=>(p>>BigInt(i))&1n;
 let L=1;while(Array.from({length:S},(_,i)=>i).some(i=>bit(P,i)!==bit(P,(i+L)%S)))L*=2;
 let d0=0;for(let i=0;i<L;i++)if(bit(P,i))d0=i;
 const K=2*S-d0+1, A=BigInt(S),pd=(P|(P<<A)|(P<<(2n*A)))>>BigInt(d0);
 let W=pd&((1n<<BigInt(K))-1n),H=1n;
 for(let t=0;t<24;t++){
  let row=0n;for(let z=H,j=0;z;z>>=1n,j++)if(z&1n)row|=P<<BigInt(j*S);
  let expected=Boolean(H&(H>>1n)&(H>>2n)),got=false;
  const mask=(1n<<BigInt(K))-1n;
  for(let v=row;v;v>>=1n)if((v&mask)===W){got=true;break;}
  if(got!==expected)throw Error("marked triple detection "+P+"/"+t);
  H=H^(H<<1n)^(H<<2n);
 }
 return [D,S,L,d0,K];
}
for(let P=1n;P<256n;P+=2n)probe(P);
console.log(probe(33n));
~~~
