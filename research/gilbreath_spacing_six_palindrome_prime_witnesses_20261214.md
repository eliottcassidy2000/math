# Spacing-six palindrome resets: actual prime witnesses and width padding

The [translated folded-residue criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/3992fdf3d5a5a8ff63ea1a89b0ae07ac42b99133) rules out three consecutive step-two heights for any admissible even palindrome. It leaves spacing six as the first candidate. Here that spacing is attained, including in actual consecutive primes, not just in the wheel model.

## One packet, both rails

The following are consecutive primes:
```
1100219, 1100243, 1100249, 1100261, 1100273, 1100279, 1100303.
```
Their half-gaps are (12,3,6,6,3,12). The common edge of the difference triangle reads (12,9,6,3,3,0), in that order. It sends the seven heights 0,6,…,36 to 3 and the six heights 1,7,…,31 to 2. The eighth height on the first rail gives 9 and the seventh on the second gives 4. Thus the congruence condition is a physically realizable gate, not merely absence of a modular contradiction. The rails are separate; this does not yield a wider *step-two* reset or a prime-3 anchored suffix.

A sieve through 5,000,000 also finds width-four even capacity at least six via (15,9,9,15) from 2,865,211 through 2,865,307, and odd capacity at least three via (9,6,6,9) from 30,029 through 30,089. Across even widths 2,4,6 the finite maxima for these two normalized spacing-six entrances were (2,1), (6,3), (7,6). No palindromes of widths 8 or 10 were seen in this same finite scan (all primes ≥5, both ends inside the cutoff). None of these are assertions of global maxima.

## All larger even widths at the wheel level

Suppose a positive prefix v=(g_0,…,g_(k−1)) has wheel-admissible mirror v||reverse(v), and write S for its half-gap sum and A for its partial sums including 0 and S. For any even width w≥2k insert w−2k copies of a positive common multiple P of the primes ≤w+1 between v and reverse(v). At each such prime the partial-sum set is exactly A∪(2S−A) mod p: the long middle goes nowhere mod p. These are precisely the original mirror residues, so the padded palindrome stays admissible. Primes >w+1 are automatic. Actual gap offsets are twice the partial sums; multiplication by 2 is invertible for odd wheel primes, and mod 2 admissibility is automatic. The first k drivers are unchanged by finite ancestry, so every merger already obtained persists through the longer row.

For a finite example at every even width ≥12, choose v=(27,3,9,3,18,27) for the even entrance, or v=(27,3,9,21,9,18) for the odd. Their first six drivers are (27,24,18,18,9,3) and (27,24,18,12,6,3), respectively. Direct application gives 18 even entrance heights starting at 0 in step 6, or 16 odd starting at 1 in step 6, all merged by the sixth fold. Check primes 3,5,7,11,13 by taking the partial-sum set above; larger primes exceed 13 sites. The gap gcd is exactly 3 in both constructions, since it already is on the prefix. This extension guarantees admissibility, not appearance of the padded packet in consecutive primes.

## Reproduce the prime scan

```js
const N=5_000_000, c=new Uint8Array(N+1), ps=[];
for(let p=2;p<=N;p++)if(!c[p]){
 if(p>=5)ps.push(p);
 for(let k=p*p;k<=N;k+=p)c[k]=1;
}
const hs=ps.slice(1).map((q,j)=>(q-ps[j])/2);
for(let k=1;k<=5;k++){
 const best=[null,null];
 for(let j=0;j+2*k<=hs.length;j++){
  const pkt=hs.slice(j,j+2*k);
  if(pkt.some((x,i)=>x!==pkt[2*k-1-i]))continue;
  let a=pkt.slice(), d=[];
  while(a.length){d.push(a[0]);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
  const G=x=>d.reduce((u,e)=>Math.abs(u-e),x);
  for(let p=0;p<2;p++){
   const h=G(p);let n=1;
   while(G(p+6*n)===h)n++;
   if(!best[p]||n>best[p].n)best[p]={n,pkt,d,h,first:ps[j],last:ps[j+2*k]};
  }
 }
 console.log(k,best);
}
```
