# Three exact prime marks attain six consecutive Mondrian rounding holes

This answers the three-prime case of [Ramanujan's two-axis compatibility question](https://github.com/eliottcassidy2000/math/blob/2d392a8f1d323657062fbc3854d17da24a12faf8/research/ramanujan-mondrian-two-prime-rounding-holes-superadditive.md). On the fixed 24-tile normalized gap-one frame 672u−275v=±1, mark **277 on the horizontal axis and 29 and 43 on the vertical axis**, all at exact valuation one. The cap of six consecutive holes is attained, twice per full fine period. All marks exceed 24.

Set u=277x, v=29·43 y, so the new form is a x−b y with a=186144, b=342925. The positive sign has base (237804,129083); the negative sign has complementary base (105121,57061). Both advance by (b,a) at progression index t. The shorter-side residues mod the weak period L=63,833,431,200 are 19,567,643,424 (negative, low) and 44,265,787,775 (positive, high). A hole occurs when a marked prime divides the corresponding divided scale. The deleted index residues are:

| slot | mod 29 | mod 43 | mod 277 |
|---|---:|---:|---:|
| low | 15 | 0 | 138 |
| high | 13 | 42 | 138 |

Starting at the high slot of t=20,080, the six responsible primes are 43,43,29,277,277,29, and the two flanks survive. Starting at high t=325,335 gives the reverse word. Seven pooled holes would require four consecutive indices on one sign, but each prime can delete at most one in any four indices there. The exact fine-period scan below shows there are only these two six-hole runs. Both begin high; their surviving-endpoint gap is 3L+(44,265,787,775−19,567,643,424) = **216,198,437,951** normalized units. Any run of at most five holes spans at most 3L. No extra shape walls occur: the bad ratios are supported on tile-area primes 2,3,5,7,11, whereas the marked ratio is nonunit at each of 29,43,277.

```js
const p=[29,43,277],B=345419,L=184800n*BigInt(B);
const a=186144n,b=342925n,x=237804n,y=129083n;
if(a*x-b*y!==1n)throw Error("seed");
const lo=a*(b-x),hi=b*y;
const hits=(i)=>p.filter((q,j)=>{
 const high=i%2,t=BigInt(i>>1);
 const s=high?(j===2?x:y):(j===2?b-x:a-y);
 return (s+(j===2?b:a)*t)%BigInt(q)===0n;
});
const M=2*B,H=Array.from({length:M},(_,i)=>hits(i));
const six=H.flatMap((v,i)=>v.length&&[1,2,3,4,5].every(k=>H[(i+k)%M].length)?[i]:[]);
const seq=i=>Array.from({length:6},(_,k)=>H[(i+k)%M][0]).join();
if(six.join()!=="40161,650671"||seq(six[0])!=="43,43,29,277,277,29"||seq(six[1])!=="29,277,277,29,43,43")throw Error("six-run census");
if(six.some(i=>H[i-1].length||H[i+6].length))throw Error("flanks");
if(3n*L+hi-lo!==216198437951n)throw Error("largest gap");

```

This is the eventual least-gap rounding sieve, not the pre-takeover aspect frontier or prime precision on the growing square ladder.
