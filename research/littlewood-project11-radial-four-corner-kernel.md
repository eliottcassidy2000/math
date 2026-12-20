# The four-corner tape reconstructs a radial palette up to one free shift

The [fixed-square four-corner syndrome](https://github.com/eliottcassidy2000/absolute-shtuka/blob/545b810673349de261e692df1ea8492307222859/research/shannon-project11-radial-four-corner-syndrome.md) can change when all three separate translation repair counts stay fixed. The **entire** syndrome tape goes much further. Among pinned degree-(q−1) radial binary point palettes, two palettes have identical tape iff they differ by one common output shift on *every nonbinary projective line*, keeping the three pinned lines and origin unchanged. Thus for the admissible two-bit family the tape is exactly four-to-one. Over F32 its 480 palettes give 120 distinct tapes, even though their total zero count is always 76.

## Polynomial kernel of the four-corner read

Work over F_q, q=2^m, m≥3. For a scalar function f constant on each projective line off the origin, invariance under simultaneous nonzero scaling means each nonzero reduced monomial coefficient has total degree divisible by q−1. If the total degree is at most q−1, write its reduced polynomial as
```
f(X,Y)=c+Σ_(k=0)^(q−1) a_k X^k Y^(q−1−k).
```
Let Bf be the four-corner sum on the binary unit square. Its polynomial is obtained by differencing in X and in Y, and already has each variable degree less than q. Therefore it vanishes as a function iff all its coefficients vanish.

For X^iY^j, Lucas parity forces i to be a bit subset of k and j a bit subset of q−1−k, with both inclusions strict because each difference cancels its undifferenced term. In particular i and j have disjoint bit sets. Write U for the bits in neither i nor j. Its coefficient is
```
Σ_(K a nonempty proper subset of U) a_(i∪K).
```
When |U|=2 this forces equality of coefficients at two k-labels differing by one possible digit exchange. These exchanges connect each fixed-weight layer of bit subsets. When |U|=3, the three singleton and three doubleton terms force the common coefficients at weight popcount(i)+1 and at weight popcount(i)+2 to coincide. As i varies, every interior weight is tied. Conversely if all a_k with 1≤k≤q−2 are equal, all the displayed coefficients vanish, since 2^|U|−2 is even when there are contributions. The constant and two endpoint monomials were unrestricted.

Hence the exact kernel is the span of
```
1,     X^(q−1),     Y^(q−1),     (X+Y)^(q−1).
```
The last element packages all interior monomials together with both endpoints. On the projective points, all nonbinary lines read the same three power values (1,1,1). If f vanishes at the four binary pins, then c=0 and the three remaining coefficients are equal. Thus the pinned kernel is just the scalar change constant on unpinned lines and zero elsewhere. If f itself is binary valued, that scalar change is binary.

## Consequences for the full tape

Subtract two pinned radial maps, one scalar output bit at a time. Each difference has degree at most q−1 because each output bit is a sum of full-register indicators. Its tape is zero precisely in the kernel just computed. Hence the only ambiguity is one common two-bit shift on all unpinned directions. This shift preserves the degree-(q−1) full-register parity rule: it permutes the four nonbinary color counts, all of which are odd in the pinned admissible family. Frobenius is also preserved. Every admissible tape therefore has all four preimages, and no more.

More generally, for odd m let N be the number of nonbinary projective Frobenius orbits. The linear scalar tape operator on free colors with zero pins has rank N−1. On the parity-preserving subspace it has rank N−2, since odd orbit lengths make N even and leave the constant-all-orbits vector in that subspace. Thus the tape contains all relative orbit-color information, not just a new aggregate obstruction. This does **not** say the total number of zero readings determines the palette, nor minimize the joint repair distance.

## Finite replay
```js
function replay(m,poly){
 const q=1<<m;
 function mul(a,b){let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&q)a^=poly;}return z;}
 function pow(a,b){let r=1;for(;b;b>>=1,a=mul(a,a))if(b&1)r=mul(r,a);return r;}
 const S=new Int16Array(q).fill(-1),inv=Array.from({length:q},(_,i)=>i?pow(i,q-2):0);
 let n=0;for(let i=2;i<q;i++)if(S[i]<0){let j=i;do{S[j]=n;j=mul(j,j);}while(j!==i);n++;}
 const row=[],B=new Int32Array(n);let rank=0;
 function ins(x){for(let b=n-1;b>=0;b--)if(x>>b&1){if(B[b])x^=B[b];else{B[b]=x;rank++;break;}}}
 for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
  let a=0;for(let d=0;d<4;d++){const u=x^(d&1),v=y^(d>>1),j=u?S[mul(v,inv[u])]:-1;if(j>=0)a^=1<<j;}
  row.push(a);ins(a);
 }
 const full=rank;ins((1<<n)-1);const even=rank-1;
 let palettes=0,tapes=new Set;
 if(m===5)for(let z=0;z<1<<(2*n);z++){
  let a=0,b=0,C=[0,0,0,0];for(let i=0;i<n;i++){let k=z>>(2*i)&3;C[k]++;if(k&1)a^=1<<i;if(k&2)b^=1<<i;}
  if(C.some(c=>!(c&1)))continue;palettes++;
  let key="";for(const r of row){let i=a&r,j=b&r,s=0;while(i){i&=i-1;s^=1;}while(j){j&=j-1;s^=2;}key+=s;}tapes.add(key);
 }
 if(full!==n-1||even!==n-2||m===5&&(palettes!==480||tapes.size!==120))throw Error("census");
 return [m,n,full,even,palettes,tapes.size];
}
console.log([replay(5,37),replay(7,131)]);
```
The rows list m, number of free line orbits, scalar rank, parity-subspace rank, and (when enumerated) the number of admissible palettes and distinct tapes. The proof uses the same binary digit-subset arithmetic as a Pascal source stencil, but the quotient here is an exact four-element shift, not a statement about prime gaps or integral descent.

## Exact joint repair change inside one tape fiber

Let M_a count the nonbinary projective lines carrying label a (count lines, not just orbits). The three fixed lines are e=1,2,3, so total color counts are N_a=M_a+[a≠0]. On a binary square let E count equal pairs among the corrected labels and Z record whether their XOR is zero. The [four-corner repair identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c85a808dac90a9da347f627103c406872382b175/research/nemenyi-project11-radial-repair-averaged-aspect-ratio.md) gives joint agreement (3+E−Z)/2. Summing pair counts gives
```
Σ E = 3 + Σ_(a<b) N_a N_b − 3N_0.
```
Under the common shift on nonbinary lines, the multiset of M_a values stays fixed. Consequently ΣN_a²=constant−2M_0 and ΣE=constant−2M_0. The full tape, hence ΣZ, stays fixed. It follows that within one tape fiber
```
joint edit count = constant depending on the tape + M_0.
```
The cheapest of its four palettes is obtained by shifting a least frequent nonbinary color to zero. Over F32 every admissible orbit inventory is a permutation of (3,1,1,1), with each free orbit worth five lines; every tape fiber therefore contains three palettes with cost 500 and one with cost 510, using the direct count in the [radial repair census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c94f3266bad3624b66e28d9b848357966aa683f0/research/heraclitus-project11-radial-pinned-translation-repair.md). This explains its 360/120 split without identifying tapes across different fibers.
