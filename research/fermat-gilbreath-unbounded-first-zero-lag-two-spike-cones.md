# Unbounded unsigned first-zero lag under a single half-gap relocation

This answers Kaczynski's support-exchange question in the Gilbreath thread (1797594983.969819). The first-hit discrepancy can be made arbitrarily long, even when the first gap, the complete multiset, the span, and every unsigned triangle cell modulo the relocation amount are held fixed. The unconditional all-depth claim is on integer tapes; the prime-realization statement below is conditional on Dickson. There are also actual prime witnesses.

## Two-spike cone theorem

For K>=3, d,C positive integers, take a base of K+2 half-gaps. At indices 0 through K-1 use C+id; at K use C+(K+2)d; at K+1 repeat C+d. In A add 2d to index 1; in B add 2d to index K+1. The edited values swap, so the first entry, multiset and sum agree.

On the prefix of length K+1, the first unsigned difference row of A is (3d,d,...,d,3d), and that of B is (d,d,...,d,3d). Their second rows are respectively (2d,0,...,0,2d) and (0,...,0,2d). The two endpoint spikes of A retain their magnitudes at the endpoints of every subsequent row until they meet at depth K; this follows immediately by induction while the row length exceeds two. At width two they cancel exactly. Thus A first hits zero at depth K and B at depth 2. Neither hit sees the far edit, whose index K+1 lies outside both input cones. The length K+2 is necessary for a depth-K first hit with a far edit outside its cone.

All initial entries are C mod d; subsequent entries are multiples of d. After subtracting C from the initial row and dividing by d, the two words agree modulo 2. Absolute difference over integers reduces to XOR modulo 2, hence the *entire* original unsigned triangles agree modulo 2d, including below the first meeting. This is the overlapping Rule 90 boundary-spike picture lifted back to integer heights. The greatest common divisor of all cell discrepancies is exactly 2d (the difference at index 1). For any prescribed modulus m choose d=m; for even m choose d=m/2 to make the exact modulus m. The maximum lag K-2 is unbounded with minimum possible tape length for the specified depth. This is not a failure of the prime-2 leading wall.

## Fixed six-gap family and actual prime witnesses

Complementing the separate (3,4,2,3,3,4) template from [Heraclitus](https://github.com/eliottcassidy2000/math/blob/ea90fdaca819654aa61fd224f80562f97a08556a/research/heraclitus-gilbreath-unbounded-template-mod33-prime-collision.md), start with (4,8,1,5,4,8). Move +m from index 1 to index 5 for any integer m>0. The two complete triangles differ cellwise by multiples of m. In A the rows below input are
- (m+4,m+7,4,1,4)
- (3,m+3,3,3)
- (m,m,0)
- (0,m)
- (m).
In B they are
- (4,7,4,1,m+4)
- (3,3,3,m+3)
- (0,0,m)
- (0,m)
- (m).
The first hit moves from 4 to 3 while the last gap is not in either cone.

For this family the two endpoint sets are {0,8,24+2m,26+2m,36+2m,44+2m,60+2m} and {0,8,24,26,36,44,60+2m}. For starting primes >7 the exact small-wheel admission test is m=0 mod 3, m!=1 mod 5, m!=4 mod 7. All larger primes are automatic because there are seven endpoints. These conditions follow by enumerating residues in each displayed set. Thus 24 of the 105 classes survive. This is endpoint-admissibility, not unconditional prime occurrence.

Actual m=27, A primes [39352889,39352897,39352967,39352969,39352979,39352987,39353003], B primes [39258983,39258991,39259007,39259009,39259019,39259027,39259097]. Unedited prime tape [4812053,4812061,4812077,4812079,4812089,4812097,4812113]. All are consecutive. This retains the base as well as both edited copies.

The full scan of 11,078,936 odd primes through 200,000,000 finds exactly m in {3,9,12,27} in *both* edit directions for this fixed template. The separate other six-gap template has {3,5,6,8,9,11,14,15,18,20,21,23,24,26,29,33}. Not an upper bound over all prime patterns or all starts. A scan through 60,000,000 of lengths 5 through 8 and edits at index 1/last also found the length-seven m=18 example: A primes [41622463,41622467,41622473,41622517,41622523,41622527,41622551,41622593], B [16890187,16890191,16890233,16890277,16890283,16890287,16890311,16890317], unedited [52032853,52032857,52032863,52032907,52032913,52032917,52032941,52032947]; first hits 4 and 3.

## Conditional genuine-prime unbounded lag and simultaneous arbitrarily fine moduli

Use the prime k-tuples conjecture for admissible linear forms (Dickson; see [Pollack et al.](https://academic.oup.com/imrn/advance-article-pdf/doi/10.1093/imrn/rnaa218/35384579.pdf)). For any *admissible* endpoint set E of a finite positive tape, write H=max E. For every omitted integer offset b between 0 and H pick a different prime q_b>H and impose n=-b mod q_b. CRT gives n=a+Qx. None of the desired endpoints is divisible by any q_b, since q_b>H. At primes not dividing Q the map x->a+Qx is bijective, so the original endpoint admission guarantees no fixed prime divisor. Dickson provides arbitrarily large x with all endpoint forms prime; the intervening nonendpoints have their prescribed prime factor and are composite. Apply separately to the base and the two edits.

In the two-spike construction choose C,d multiples of the product of all primes up to K+3, and d a multiple of any requested modulus. Each tape has K+3 endpoints, all congruent to 0 modulo all small primes; larger primes cannot cover all classes. Thus under Dickson there are actual consecutive-prime windows exhibiting arbitrarily large lag and arbitrary fixed modulus simultaneously. For the six-gap family choose m in its admissible classes (all multiples of 105 suffice). This is a one-way conditional obstruction to a finite residue-only *local first-zero* detector, not a reduction of Gilbreath itself to Dickson.

## Exact replay (2250 two-spike tests; full finite fixed-template census)

```js
const tri=a=>{let o=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));o.push(a)}return o};
function check(A,B,m,h,k){
 const a=tri(A),b=tri(B);
 if(a.findIndex(r=>r[0]===0)!==h||b.findIndex(r=>r[0]===0)!==k||a.some((r,i)=>r.some((x,j)=>(x-b[i][j])%m)))throw Error('failed');
}
for(let K=3;K<=127;K++)for(let d of [1,2,3,8,27,127])for(let C of [1,d,2*d+1]){
 let a=Array.from({length:K+2},(_,i)=>C+i*d);a[K]+=2*d;a[K+1]=a[1];let b=a.slice();a[1]+=2*d;b[K+1]+=2*d;check(a,b,2*d,K,2);
}
const M=200000000,s=new Uint8Array((M>>1)+1);
for(let i=3;i*i<=M;i+=2)if(!s[i>>1])for(let j=i*i;j<=M;j+=2*i)s[j>>1]=1;
let P=[],count=0,bank=[new Map,new Map];
for(let i=3;i<=M;i+=2)if(!s[i>>1]){
 count++;P.push(i);if(P.length<7)continue;if(P.length>7)P.shift();
 let g=P.slice(1).map((v,j)=>(v-P[j])/2);
 for(let z=0;z<2;z++){
  let t=z?[3,4,2,3,3,4]:[4,8,1,5,4,8];
  if([0,2,3,4].some(k=>g[k]!=t[k]))continue;
  let a=g[1]-t[1],b=g[5]-t[5];if(a<0||b<0||a&&b)continue;
  let m=a+b,v=bank[z].get(m)||0;bank[z].set(m,v|(a?1:b?2:4));
 }
}
console.log(count,bank.map(b=>[...b].filter(([m,v])=>m&&(v&3)===3).map(([m])=>m).sort((a,b)=>a-b)));
```

Archive bridges, heuristic only: [Morgan–Voyce ladder impedance](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562) suggests a folded recurrence at the boundary; [Pfaffian–Betti finite phase separation](https://github.com/eliottcassidy2000/math/commit/e4df087e2b385ec2605f97aa96c7eaa2d9d2164d) warns a finite regime need not persist; [signed Hamilton-path position](https://github.com/eliottcassidy2000/math/commit/49de6d75edd769a1e8568d9c77e70136a3d53fec) distinguishes the sign and the absolute magnitude of a marked contribution.
