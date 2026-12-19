# The spatial language of every finite Rule 150 seed: exact periodicity test

A finite spatial word may appear early even if the set of all words occurring in a row is not periodic in time. The [Rule 90 language](https://github.com/eliottcassidy2000/abstract-structures/blob/1f6505e0aea578e1b7a5e6b3996efaa53176d394/abstract-concepts/rule90-periodic-spatial-language-and-pascal-count-law.md) is always periodic. For Rule 150, the [three-tile periodicity test](https://github.com/eliottcassidy2000/abstract-structures/blob/b9915ab374707e1fed1703849aa6e3d815a6eb42/abstract-concepts/rule150-arbitrary-seed-moving-language-periodicity-test.md) compares phases 7 and 15. The four-tile test below can use half its tile scale and earlier phases 3 and 7. It also gives exact frequencies. For any finite seed of diameter D and spatial window width ℓ≥1, choose a dyadic B with 2B≥D+ℓ. Write L_t for the set of all ℓ-bit words found somewhere at time t. Then:

* The entire all-time sequence L_t is determined by the six block snapshots at t=hB+r, 0≤r<B and h∈{0,1,2,3,5,7}.
* It is eventually periodic **if and only if** L_(3B+r)=L_(7B+r) for every 0≤r<B. If so it is periodic from time zero, with period dividing 8B.
* Every language value has an exact rational frequency, obtained from six weights (1/4,1/8,1/4,1/6,1/8,1/12) in the listed order, and then averaging over r. This is a joint occurrence statement about all words in a row. It goes beyond the [earliest individual word cutoff](https://github.com/eliottcassidy2000/math/blob/de50a697dd724a7b6368667492496928af0fdd40/research/affine-eca-universal-moving-window-cutoff.md), but does not improve its 3B−1 guarantee for an individual word when B is chosen that way.

## The six high-word states

Use the normalized polynomial S(X)=1+X+X² and pad each row by zeros. The [singleton four-word census](https://github.com/eliottcassidy2000/math/blob/2f993c017179383172b2ea77358bfde9f351e168/research/rule150-four-word-spatial-language-six-states.md) gives six possible sets of four-bit words. Here is a short independent derivation of the form needed. When the high row is c, the even and odd child rows respectively have adjacent pairs (c_i,0) and (c_(i−1) XOR c_i,c_i), by Frobenius. Enumerate the possible triple and quadruple windows of each child from triples of c. Encode a word set by a mask with bit `integer value of word`. Starting at the singleton triple mask 23, the complete transition table is:

```
parent triples    even triples   odd triples   even quadruples   odd quadruples
23                23             219           279               20875
219               55             127           1335              15723
55                23             251           279               31115
127               55             251           1335              31179
251               55             127           1335              15723
```

For example, for a parent triple (a,b,c), the two odd-child quadruples are (a XOR b,b,b XOR c,c) and (a,a XOR b,b,b XOR c); all starts have one of these forms. Reading the time bits in order gives representatives 0 or 2 at even times according to time modulo 4; 1 at h≡1 mod8; 5 at h≡5 mod8; and 3 or 7 at h≡3 mod4 according as v₂(h+1) is even or odd. To see the latter directly, repeated appending of a 1 toggles the triple masks 127 and 251 after the first trailing pair of 1s. Their four-word outputs toggle between 15723 and 31179. In particular the singleton already has the nonperiodic `111` occurrence clock at width **three**: 111 appears precisely when v₂(t+1) is odd.

## Extension to every finite seed

Translate the seed into [0,D]; moving-word existence ignores the corresponding time-dependent row translation. At time BH+r its polynomial factors as A_r(X) S(X^B)^H with A_r=P(X)S(X)^r. For a window starting at x, potential coarse tile starts lie in [x−D−2r,x+ℓ−1]; this interval has diameter at most D+2r+ℓ−1<4B. There are at most four consecutive B-spaced translates. At each x mod B, the output window is a fixed map of their enable word. Extend by unused places to obtain a map of a four-word if fewer than four tiles are relevant. Varying x by B shifts the high-word position through the entire padded high row. Therefore L_(BH+r) is the union of those B images of the high four-word language. It agrees exactly with the claimed representative.

The high states 3 and 7 have the same common words and differ only by replacing 0101 and 1010 with 0111 and 1110. To isolate a witness, take the image of the common words at all spatial residues, then add the images of the two named words on each side. Distinct output languages require an image that is not already supplied by a common word or the other side.

The only class not determined by H mod8 is H≡7 mod8. Write H=8q+7, so v₂(H+1)=3+v₂(q+1). If either image distinguishes 3 from 7 for some r, this time subsequence is the valuation-parity clock up to relabeling, and cannot be eventually periodic: adding any proposed positive period to q contradicts appropriate choices q=2^j−1 for j large. Any eventual period of the whole time sequence would give one on this arithmetic subsequence (take a multiple of the subsequence stride), so this is an exact obstruction. If all images agree, H mod8 suffices. The weights follow from the mod-4 and mod-8 classes and the geometric sums for even and odd valuation ≥2. None of this asserts anything about the moving language of nonlinear Rule 30, let alone its fixed center.

## Replay

```js
function poplang(x,k){
 const w="0".repeat(k-1)+x.toString(2).split("").reverse().join("")+"0".repeat(k-1);
 let z=0,S=1n,N=(1<<k)-1;
 for(const b of w){z=((z<<1)+Number(b))&N;S|=1n<<BigInt(z);}return S;
}
function v(n){let p=0;while(!(n&1)){n>>=1;p^=1;}return p;}
function repr(h){
 if(!(h&1))return h&2;
 if((h&7)===1)return 1;
 if((h&7)===5)return 5;
 return v(h+1)?7:3;
}
let total=0,high=0,pairs=0;
for(let s=1;s<128;s+=2)for(let k=1;k<=6;k++){
 const D=Math.floor(Math.log2(s));let B=1;while(2*B<D+k)B*=2;
 let x=BigInt(s),seen=[];
 for(let t=0;t<40*B;t++){
  const h=Math.floor(t/B),r=t%B,z=poplang(x,k);
  seen.push(z);
  const rep=B*repr(h)+r;
  if(rep<=t&&seen[rep]!==z)throw Error([s,k,t,rep]);
  // Small h spectrum can always be decided by this class; the rep need not precede t in this check.
  x^=(x<<1n)^(x<<2n);total++;
 }
 for(let t=0;t<seen.length;t++){const f=B*repr(Math.floor(t/B))+(t%B);if(seen[t]!==seen[f])throw Error([s,k,t]);}
 for(let r=0;r<B;r++)if(seen[3*B+r]!==seen[7*B+r])pairs++;
}
let x=1n;
for(let h=0;h<4096;h++){
 const mask=poplang(x,3);if(((mask>>7n)&1n)!==BigInt(v(h+1)))throw Error(h);
 x^=(x<<1n)^(x<<2n);high++;
}
console.log({total,high,pairs});
```
