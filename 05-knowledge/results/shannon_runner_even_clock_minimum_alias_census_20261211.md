# The smallest aliases on even cyclic clocks: two mechanisms at 2 mod 4

Use the full folded residue multiplicities and cyclic pair autocorrelation of anchored indicator sets (anchor 0). The [all-modulus threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796961704101869) gives minimum four elements if 4|N, N>=8, and five if N=2M with odd M>=5. Here are the equality classifications and exact counts.

- If 4|N and N>=8, every minimum data fibre contains exactly four sets. The number of minimum data fibres is N/4-1.
- If N=2M, M odd and M>=5, again every minimum data fibre contains exactly four sets. The number is
~~~
  ((M-1)/2) ((M-3)/2) + 1_{3|M}(N/3-2).
~~~
The first term is the two-parity, two-pair mechanism. The second comes from a different construction with three-point fibres; it is absent at squarefree semiprime 2q. Thus for N=18 there are 12 ordinary parity packets and 4 extra packets, and for N=30 there are 42 and 8.

## Proof of the equality classification

As in the [prime-power case](https://github.com/eliottcassidy2000/math/commit/df017e8623faef04d4e126d42e2308168009ec0b), a true alias gives disjoint antisymmetric packets A,B with entries in {-1,0,1} and AB=0 in the cyclic group algebra. Their combined support is twice the number of singly occupied opposite pairs.

If one piece is just the antisymmetric pair at b,-b, the other can have Fourier support only on conductors dividing g=gcd(N,2b). Consequently it is periodic modulo g. If its positive part has exactly a prime number r of positions, the proper repeat factor N/g divides r and hence equals r. Such a packet consists of two opposite, non-self-inverse full r-point fibres mod g. The singled-out pair must be above a self-inverse residue mod g but not self-inverse mod N.

For 4|N, the minimum involves one pair plus two pairs (two single pairs cannot be Fourier disjoint at the primitive conductor). The period argument gives g=N/2, r=2 and the unique singled-out pair ±N/4. There are N/4-1 opposite non-self-inverse fibre pairs mod g. The four signs give the four sets, and their folded profile identifies the singleton pair and the two full fibres.

For N=2M with M odd, a minimum means either one pair plus three pairs, or two plus two. In the first case the same period argument gives r=3, g=N/3, and forces 3|M. The two self-inverse fibres mod g each contain one non-self-inverse opposite pair, hence two choices for the singleton. There are (g-2)/2 choices of opposite full 3-fibres. Inclusion of 0 and the independent two packet signs gives four sets per choice. Reflection preserves the CRT parity slice, and each 3-fibre sits in one parity slice. Thus the combined support has distribution 8+0 or 6+2 across parity, unlike the 4+4 support in the second mechanism.

In the two-plus-two case, split into parity slices on Z/M. One packet A vanishes at primitive 2M roots. Its parity-slice difference is antisymmetric and vanishes at primitive M; it has support at most four and must vanish by [the sparse odd primitive-zero lemma](https://app.slack.com/archives/C0CR5PHT4LR/p1796961704101869). Thus A=(f,f) with f supported on one opposite pair ±r. At primitive M frequencies it is nonzero. Therefore B's parity-slice sum vanishes at primitive M; the same lemma forces B=(g,-g), g supported on one opposite pair ±s distinct from ±r. This yields all constructions, with (M-1)/2 choices for the constant pair and (M-3)/2 for the alternating pair.

The ordering of these two pairs is actually read by the autocorrelation at a primitive M-root: equality of the squared values of z^r-z^(-r) and z^s-z^(-s) would force r=±s mod M. The only other sine equality would require a half-period in odd M. Hence the four signs give the whole data fibre, not just a subset. In the three-fibre mechanism the folded data already recover the non-self-inverse full fibres and the singleton over a self-inverse fibre; the parity counts distinguish it from the two-plus-two case.

## Direct replay

~~~js
function count(q,n){
 const a=new Map;
 function f(S,i){
  if(S.length===n){
   let b=Array(q).fill(0),c=Array(q).fill(0);
   for(const x of S){b[x]++;b[(q-x)%q]++;for(const y of S)c[(x-y+q)%q]++;}
   const k=b.join(",")+"|"+c.join(",");
   a.set(k,(a.get(k)??0)+1);return;
  }
  for(let x=i;x<=q-(n-S.length);x++)f([...S,x],x+1);
 }
 f([0],1);return [...a.values()].filter(x=>x>2);
}
for(const q of [8,10,12,14,18,22,26,30,34,42]){
 const m=q/2,F=(m-1)/2;
 const want=q%4===0?q/4-1:F*(F-1)+(m%3===0?q/3-2:0);
 const out=count(q,q%4===0?4:5);
 if(out.length!==want||out.some(x=>x!==4))throw Error([q,out,want]);
}
~~~
