# A fixed prime prefix funds a moving terminal band via Pascal faces

The [whole-edge projection cover](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) ORs aligned block witnesses, while the [separate cutoff](https://github.com/eliottcassidy2000/math/blob/e3b3aa9ddaa0dd37624b3872492d936d0a3d1ee6/research/gilbreath_permanent_binary_tail_separate_cutoff_and_resolution_20261214.md) compares pairs and the [moving-band decoder](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) takes higher-order faces. Combining the OR over known panels with face cancellation gives a **moving terminal band for every continuation**, not just for the observed future rows.

## Face restriction and all-phase cover

At endpoint N (zero-indexed among odd primes), write c_k for the reversed Newton bits. For an aligned reversed address block of width M=2^m, define its transformed vector v_H(s), for 0<=s<M, by Pascal inversion of the block of labels with reversed addresses MH,...,MH+M−1. Then

    v_H(s) = XOR_{h submask H} c_(Mh+s).

Let D be a power of two, take r>=1, set step d=2D/2^r with d>=M, and set C=2D−d. Take 2^r known forward-label blocks of length M with endpoints i,i+d,...,i+C. Suppose i≡N mod M, i+C<=N, and N<2D. Their smallest reversed address is N−(i+C), in [0,d). The remaining blocks toggle exactly the r binary positions of d,2d,...,D. XOR all their vectors: the terms that omit even one of those r positions cancel an even number of times, so each nonzero output at s witnesses some c_k=1 with

    C <= k <= N,   k≡s (mod M).

Thus the driver lies among the last d possible orders at that endpoint. For different s the witnesses cannot coincide.

OR the resulting face vectors over known panels, separately for each phase i mod M. Once all M coordinates are covered in every phase in a prefix of Z labels, *every* endpoint with Z−1<=N<2D is certified. All panels used are already in the fixed prefix. The label sequence after it can be anything: neither its magnitudes nor its bits are read by this certificate.

## Exact finite thresholds on the genuine prefix

For D=524,288:
    
    channels M    face rank r    moving band d    labels Z for full coverage    targets Z−1 ... 2D−1
      256             1           524,288                 529,938                    518,639
      256             4            65,536                 987,498                     61,079
      256             7             8,192               1,044,970                      3,607
      128             9             2,048               1,048,509                         68
       64            10             1,024               1,048,354                        223

For the 256-channel rank-seven certificate the last fixed label is prime 16,230,449. It guarantees 256 distinct paid drivers (binary mass 512) in orders at least 1,040,384 for every endpoint in the stated interval, hence in the last 8,192 orders or fewer. The 64-channel example places paid drivers within the last 1,024 orders for each of 223 successive endpoints. This improves fixed-cutoff coverage in a different way: the location is relative to the future endpoint. It does **not** guarantee any designated height, any inequality inside those bands, or any unlimited future interval.

Archive draws: [Frobenius address charts](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/ramified-frobenius) separate high and low digits without forgetting the transport; [local edits/global reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read) counts distinct witnesses by their disjoint address lanes; [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) suggests canceling every lower face before making the coverage union.

## Exact replay (JavaScript)
```js
const scan = (L,M,ds)=>{
 const C=new Uint8Array(20000000),P=[];
 for(let p=2;p<C.length&&P.length<L;p++)if(!C[p]){
  if(p>2)P.push(p);if(p*p<C.length)for(let j=p*p;j<C.length;j+=p)C[j]=1;
 }
 if(P.length<L)throw Error("endpoint");
 const all=(1n<<BigInt(M))-1n,sh=Array.from({length:Math.log2(M)},(_,i)=>2**i);
 const dst=sh.map(h=>{let z=0n;const yy=(1n<<BigInt(h))-1n;for(let j=h;j<M;j+=2*h)z|=yy<<BigInt(j);return z;});
 let b=0n;const Y=[];
 for(let i=0;i<L;i++){
   b=((b<<1n)|BigInt((P[i]>>1)&1))&all;
   let z=b;for(let j=0;j<sh.length;j++)z^=(z<<BigInt(sh[j]))&dst[j];
   Y.push(z);
 }
 const ans=[];
 for(const [D,r] of ds){
   const count=2**r, step=2*D/count, span=(count-1)*step;
   const seen=Array(M).fill(0n);let remaining=M, threshold=0;
   for(let i=M-1+span;i<L;i++){
      const phase=i&(M-1);
      if(seen[phase]===all)continue;
      let bit=0n;for(let j=0;j<count;j++)bit^=Y[i-j*step];
      seen[phase]|=bit;
      if(seen[phase]===all&&!--remaining){threshold=i+1;break;}
   }
   ans.push([D,r,step,threshold,threshold?P[threshold-1]:0,remaining]);
 }
 return ans;
};
const tests=[
 [256,[[524288,1],[524288,4],[524288,7]],[529938,987498,1044970]],
 [128,[[524288,9]],[1048509]],
 [64,[[524288,10]],[1048354]]
];
for(const [M,cases,want] of tests){
  const got=scan(1055000,M,cases);
  if(got.map(x=>x[3]).join()!=want.join())throw Error("coverage threshold");
}
```
