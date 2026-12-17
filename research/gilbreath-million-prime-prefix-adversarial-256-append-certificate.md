# The million-prime prefix withstands 256 adversarial appends

Take the actual first million half-gaps after 3, ending at prime 15,485,917. Append any **256 integers between 0 and 738** as proposed half-gaps. Every new left endpoint in the half-gap triangle is binary. Moreover, the entrance interval before each of the 256 appends stays complete and contains the whole range [0,738]. No primality, wheel condition, or probabilistic assumption is placed on these 256 inputs. The result is finite and tied to this one prefix.

## Proof: disjoint strips retain the shared parity mask

The [million-prefix replay](https://github.com/eliottcassidy2000/math/blob/dab47e90cc954a1063d5d5ec81d8c1da25dc5b56/research/gilbreath-prime2-million-append-complete-interval-replay.md) shows that the initial right edge is binary at depths ≥146, and bounded everywhere by 77. Let C≥77 be a cap on each of k arbitrary appends, and P≥k a power of two. At step j+1 for 0≤j<k, the old edge's parity is the subset Pascal transform of the reversed half-gap tape. Only its first j input bits are unknown. An unknown bit at index i<j<P contributes to output depth d only when i is a binary submask of d. Therefore in any given residue class r modulo P, all unknown bits change the known outputs by one *common* flip. In any strip of depths, if that class has n0 predicted zeros and n1 predicted ones with the unknowns set to zero, it contributes at least min(n0,n1) ones in every hypothetical continuation.

Start the first strip at depth 146. Each strip begins where the previous strip stopped. Stop when the total over its residue classes reaches C−1. By induction the old edge is binary throughout that strip. The new edge starts with a value in [0,C] and all earlier folds have centers in [0,C], so its first value in the strip is also in [0,C]. A center 0 leaves it unchanged; a center 1 lowers any value above 1 by one and preserves the set {0,1}. Hence the new edge is binary from the end of the strip onward. This passes the current left-endpoint test and supplies the binary start for the next strip. In addition, the old edge's binary tail contains at least C−1 ones, so its complete entrance interval follows from the [reverse-fold criterion](https://github.com/eliottcassidy2000/math/blob/e9d3f989bc4db3e87287edbc7313dbcd6f4a6da3/research/gilbreath-prime2-reverse-fold-gap-interval.md): the reverse radius is at least C by the time it sees any nonbinary driver, and cannot decrease while incorporating the rest.

## Exact replay

The last column gives the guaranteed binary start depth after the final hypothetical append. These are proven sufficient horizons, not claims of optimality.

```text
cap     appends     low modulus     final binary depth
77      16          16              3207
77      64          64              16212
738     64          64              111579
738     256         256             521969
```

```js
const N=1000000,X=15500000,Z=new Uint8Array((X>>>4)+1);
const hit=x=>Z[x>>>4]&(1<<((x>>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!hit(p))
 for(let i=p*p;i<=X;i+=2*p)Z[i>>>4]|=1<<((i>>>1)&7);
const b=new Uint8Array(N);let t=0,last=3;
for(let p=5;p<=X&&t<N;p+=2)if(!hit(p)){b[t++]=(p-last)/2&1;last=p;}
if(t!==N||last!==15485917)throw Error("prefix");
function test(C,k,D){const P=2**Math.ceil(Math.log2(k));if(D>N)throw D;
let frontier=146;for(let j=0;j<k;j++){const a=new Uint8Array(D);for(let i=j;i<D;i++)a[i]=b[N-1-i+j];
for(let p=1;p<D;p*=2)for(let s=0;s<D;s+=2*p)for(let u=0;u<p;u++)a[s+p+u]^=a[s+u];
const ct=Array.from({length:P},()=>[0,0]);let v=0;for(;v<C-1&&frontier<D;frontier++){let k=frontier%P,s=a[frontier];if(ct[k][s]<ct[k][1-s])v++;ct[k][s]++;}if(v<C-1)throw [C,k,j,frontier];}
return [C,k,P,D,frontier];}
for(const [a,k,d,w] of [[77,16,4096,3207],[77,64,32768,16212],
                         [738,64,131072,111579],[738,256,524288,521969]])
 if(test(a,k,d)[4]!==w)throw Error([a,k,w]);
```

The hypergraph matching and exact weighted-tile tests provide tighter bounds for one or two specific appends. These disjoint strips instead certify an entire bounded adversarial word at once, keeping only the correlation the unknown low bits share. This does not contradict arbitrarily late synthetic failures: the protected horizon is finite and requires the indicated cap.
